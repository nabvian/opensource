import json
import sys

import numpy as np

QUANTITIES = ("flu", "kerma", "emean", "hvl1_al", "hvl2_al", "hvl1_cu")


def ulps(a, b):
    if a == b:
        return 0
    ia = np.array([a], dtype=np.float64).view(np.int64)[0]
    ib = np.array([b], dtype=np.float64).view(np.int64)[0]
    return int(abs(int(ia) - int(ib)))


def compare(ref, rust):
    k1, k2 = np.array(ref["k"]), np.array(rust["k"])
    s1, s2 = np.array(ref["spk"]), np.array(rust["spk"])
    row = dict(id=ref["id"], bins=len(k1), k_identical=bool(len(k1) == len(k2) and (k1 == k2).all()))
    if len(s1) != len(s2):
        row["error"] = "bin count differs"
        return row
    peak = s1.max()
    sig = s1 > 1e-6 * peak
    rel = np.abs(s2 - s1) / np.where(s1 != 0, np.abs(s1), 1.0)
    row["identical_bins"] = int((s1 == s2).sum())
    row["max_rel_bin"] = float(rel.max())
    row["max_rel_bin_k"] = float(k1[rel.argmax()])
    row["max_rel_bin_significant"] = float(rel[sig].max()) if sig.any() else 0.0
    row["max_abs_bin_over_peak"] = float(np.abs(s2 - s1).max() / peak)
    for q in QUANTITIES:
        if q in ref and q in rust:
            row[q] = (ref[q], rust[q], (rust[q] - ref[q]) / ref[q], ulps(ref[q], rust[q]))
    row["seconds"] = (ref["seconds"], rust["seconds"])
    return row


def fmt(x):
    return f"{x:.2e}" if x else "0"


def main(cases_path, ref_path, rust_path, out_path):
    cases = {c["id"]: c for c in json.load(open(cases_path))}
    ref = json.load(open(ref_path))
    rust = {r["id"]: r for r in json.load(open(rust_path))["results"]}
    rows = [compare(r, rust[r["id"]]) for r in ref["results"]]
    worst = {q: max(abs(r[q][2]) for r in rows if q in r) for q in QUANTITIES}
    t_py = sum(r["seconds"][0] for r in rows)
    t_rs = sum(r["seconds"][1] for r in rows)
    L = []
    L.append("# SpekPy vs spectrix comparison\n")
    L.append(f"Reference: SpekPy {ref['spekpy']} (numpy {ref['numpy']}), run in an isolated venv with `python -I`.")
    L.append("Rust: `spectrix` (this workspace), release build, pure-Rust libm.\n")
    L.append("All runs use `mu_data_source='pene'` and the analytic Kramers (`classical`) bremsstrahlung")
    L.append("cross-section in place of SpekPy's NIST-derived `NIST.npz`, which is not used.")
    L.append("SpekPy was forced to the same cross-section by wrapping `SpekAniso.__init__` inside the harness process;")
    L.append("SpekPy's own files are unchanged. Shape functions, electron tables, attenuation and kerma follow each physics mode.\n")
    L.append(f"Cases: {len(rows)}. Total time SpekPy {t_py:.1f} s, Rust {t_rs:.1f} s (speed-up {t_py / t_rs:.0f}x).\n")
    L.append("## Worst case over all cases (relative difference, Rust vs SpekPy)\n")
    L.append("| Quantity | Max abs relative difference |")
    L.append("|---|---|")
    L.append(f"| Spectrum bin, any bin | {fmt(max(r['max_rel_bin'] for r in rows))} |")
    L.append(f"| Spectrum bin, bins above 1e-6 of peak | {fmt(max(r['max_rel_bin_significant'] for r in rows))} |")
    L.append(f"| Spectrum bin abs difference / peak | {fmt(max(r['max_abs_bin_over_peak'] for r in rows))} |")
    for q in QUANTITIES:
        L.append(f"| {q} | {fmt(worst[q])} |")
    identical = sum(r["identical_bins"] for r in rows)
    total = sum(r["bins"] for r in rows)
    L.append(f"\nBit-identical spectrum bins: {identical} of {total} ({100 * identical / total:.1f} %).")
    exact = {q: sum(1 for r in rows if q in r and r[q][3] == 0) for q in QUANTITIES}
    L.append("Bit-identical integral quantities: " + ", ".join(f"{q} {exact[q]}/{len(rows)}" for q in QUANTITIES) + ".\n")
    L.append("## Per case\n")
    L.append("| Case | Bins | k identical | Identical bins | Max rel bin (k keV) | Max rel bin >1e-6 peak | flu | kerma | emean | HVL1 Al | HVL2 Al | HVL1 Cu | SpekPy s | Rust s |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        q = [fmt(abs(r[x][2])) if x in r else "-" for x in QUANTITIES]
        L.append(
            f"| {r['id']} | {r['bins']} | {'yes' if r['k_identical'] else 'NO'} | {r['identical_bins']} | "
            f"{fmt(r['max_rel_bin'])} ({r['max_rel_bin_k']:g}) | {fmt(r['max_rel_bin_significant'])} | "
            + " | ".join(q)
            + f" | {r['seconds'][0]:.2f} | {r['seconds'][1]:.3f} |"
        )
    L.append("\n## Values (SpekPy / Rust)\n")
    L.append("| Case | HVL1 Al mm | HVL2 Al mm | HVL1 Cu mm | Mean energy keV | Air kerma uGy (1 mAs, 100 cm) |")
    L.append("|---|---|---|---|---|---|")
    for r in rows:
        L.append(
            f"| {r['id']} | {r['hvl1_al'][0]:.6f} / {r['hvl1_al'][1]:.6f} | {r['hvl2_al'][0]:.6f} / {r['hvl2_al'][1]:.6f} | "
            f"{r['hvl1_cu'][0]:.6f} / {r['hvl1_cu'][1]:.6f} | {r['emean'][0]:.6f} / {r['emean'][1]:.6f} | "
            f"{r['kerma'][0]:.6f} / {r['kerma'][1]:.6f} |"
        )
    dropped = sorted({tuple(d) for c in cases.values() for d in c.get("dropped", [])})
    if dropped:
        L.append("\nFilters removed from the IEC presets on both sides (NIST-derived composition): "
                 + ", ".join(f"{n} {t} mm" for n, t in dropped) + ".")
    open(out_path, "w").write("\n".join(L) + "\n")
    print(f"worst: {worst}")


if __name__ == "__main__":
    main(*sys.argv[1:5])
