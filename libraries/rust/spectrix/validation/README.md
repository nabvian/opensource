# Validation

Two checks:

| Check | Question it answers | Result file |
|---|---|---|
| **SpekPy comparison** | Does Spectrix reproduce SpekPy 2.5.4, operation for operation? | [`REPORT.md`](REPORT.md) |
| **PTB comparison** | How close is Spectrix to measured reference beams? | [`PTB_REPORT.md`](PTB_REPORT.md) |

[`OPEN_DATA_CHECKS.md`](OPEN_DATA_CHECKS.md) compares the open data (EPICS2025, BremsLib, computed μen/ρ) with SpekPy's PENELOPE tables.

## Results

**SpekPy comparison** (97 cases):

| Quantity | Worst relative difference |
|---|---|
| Spectrum bin, any | 6.2e-13 |
| Spectrum bin above 1e-6 × peak | 2.1e-14 |
| Fluence, air kerma, mean energy | 4.4e-16 |
| HVL1, HVL2 (Al), HVL1 (Cu) | 3.7e-15 |

The energy grid is bit-identical in every case. Spectrix ran the suite in 0.7 s, against 19.4 s for SpekPy.

**PTB comparison** (IEC RQR2–10 and RQA2–10, open data):

| | HVL1 Al | HVL2 Al | HVL1 Cu | HVL2 Cu | Mean energy |
|---|---|---|---|---|---|
| Mean difference | 0.8% | 0.5% | 0.7% | 1.3% | 0.5% |
| Worst | +1.7% | −0.9% | −3.3% | −2.3% | −1.7% |

## About the PTB reference values

The reference values come from U. Ankerhold, *Catalogue of X-ray spectra and their characteristic data*, PTB-Bericht Dos-34 (2000), [doi:10.7795/110.20190315B](https://doi.org/10.7795/110.20190315B). They were checked against the report itself.

**How PTB obtained them.** PTB measured pulse-height spectra with a germanium spectrometer at 1.0 m and unfolded them into fluence spectra. HVLs and mean energies were then calculated from these measured spectra, assuming narrow-beam exponential attenuation, the same definition Spectrix uses.

PTB's calculation used their own coefficients: μen/ρ of air from Hubbell, and μ/ρ from the Photcoef program. Spectrix uses EPICS2025, so a small difference between coefficient sets is part of any comparison.

**Reference values.** All 90 values used here (18 qualities × HVL1 Al, HVL2 Al, HVL1 Cu, HVL2 Cu, mean energy) match the report's Table 4.34 exactly.

**Set-up.** The presets match PTB's Tables 2.3 and 2.4 in every respect but one:

| Item | PTB report | Presets |
|---|---|---|
| Anode | tungsten, 20° | same |
| Distance | 1.0 m | same (1 m of air) |
| Window | 1.0 mm Be up to 120 kV; 7 mm Be at 150 kV | same |
| Total Al filtration, RQR2–10 and RQA2–9 | as tabulated | same |
| Total Al filtration, **RQA10** | **50.0 mm** | **42.5 mm** |

Apart from RQA10, the filtrations are PTB's own and were not fitted to the results.

The RQA10 case cannot be settled from the report alone:

| RQA10 filtration | HVL1 Al | HVL2 Al | HVL1 Cu | HVL2 Cu | Mean energy |
|---|---|---|---|---|---|
| 42.5 mm Al (preset, used in the tables above) | −0.7% | −0.8% | −3.3% | −2.3% | −1.7% |
| 50.0 mm Al (PTB Table 2.4) | +2.5% | +1.7% | +5.0% | +3.2% | +1.2% |

PTB's measured RQA10 values fall between the two.

**Not modelled: the monitor chamber.** PTB's set-up also has a 250 µm Kapton monitor chamber. A sensitivity check modelled it as 250 µm of polyimide (C₂₂H₁₀N₂O₅, 1.42 g/cm³) and used PTB's reference air density (1.1974 × 10⁻³ g/cm³) instead of the standard-atmosphere value. The results:

| | HVL1 Al | Mean energy | Other quantities |
|---|---|---|---|
| Mean difference from PTB | 0.82% → 0.97% | 0.52% → 0.48% | change by less than 0.15% |
| RQR9 HVL1 Al | +1.7% → +2.0% | | |

The conclusions do not change.

**PTB's own uncertainty.** PTB reports the uncertainty components of the HVL rather than one combined value:

| Component | Effect on HVL |
|---|---|
| Low-energy cut-off of the measured spectra | 0.1–1.5% (0.1–0.4% for mean energies above 58 keV) |
| High-energy tail | under 0.5% |
| Tube voltage | negligible at their 10 V accuracy |

The average Spectrix differences (0.5–1.3%) are of the same size as these components. The +1 to +2% HVL1 Al offset of the softest qualities (RQR) is slightly larger.

PTB permits copies of the report for personal use only, so it is cited here but not included in this repository.

## Running

Run every command from the repository root. You need:
- the SpekPy data folder (`$SPEKPY_DATA`);
- for the open-data checks, a folder `$OPEN` containing `epics2025/EPDL2025.ALL`, `epics2025/EADL2025.ALL` and `bremslib/BremsLib_v2.0.zip`.

**SpekPy comparison.** SpekPy runs as the reference in an isolated Python environment:

```bash
python3 -m venv "$VENV"
"$VENV/bin/python" -I -m pip install numpy scipy matplotlib spekpy==2.5.4
"$VENV/bin/python" -I validation/cases.py "$SPEKPY_DATA/state_def" cases.json
"$VENV/bin/python" -I validation/reference.py cases.json spekpy.json
cargo run --release -p spectrix-validation --bin run_cases -- "$SPEKPY_DATA" cases.json rust.json
"$VENV/bin/python" -I validation/compare.py cases.json spekpy.json rust.json validation/REPORT.md
```

**PTB comparison and open-data checks:**

```bash
cargo run --release -p spectrix-validation --bin ptb_presets -- "$SPEKPY_DATA" "$OPEN" validation/PTB_REPORT.md
cargo run --release -p spectrix-validation --bin open_checks -- "$OPEN" "$SPEKPY_DATA" > checks.txt
```

## How the SpekPy comparison is set up

Cases:
- **W anode, 12°:** 50, 70, 80, 90, 100, 110, 120, 125 and 150 kVp. Three filtrations (2.5 mm Al; 3 mm Al + 0.1 mm Cu; 0.8 mm Be + 2.5 mm Al + 0.2 mm Cu), each with the `casim` and `classical` models.
- **IEC presets:** RQR2–10 and RQA2–10, both PTB and SSM.
- **Other physics models:** `kqp`, `sim`, `uni` and `diff` at 100 kVp.
- **Edge cases:** 0.2 keV bins, a Mo anode, and a 5 µm transmission target.

How the comparison avoids NIST data:
- Both programs use the analytic Kramers bremsstrahlung cross-section and SpekPy's PENELOPE (`pene`) attenuation tables. SpekPy is switched to Kramers by wrapping `SpekAniso.__init__` in the test process; its files are not changed.
- The presets' air layer is removed on both sides, because its composition in SpekPy's data is NIST-derived.

## Why the results are not all bit-identical

Spectrix follows SpekPy's arithmetic order, operation for operation. The remaining last-bit differences come from three sources:

1. **Elementary functions.** numpy uses the platform's maths library; Spectrix uses pure-Rust `libm`, so that its own results are the same on every platform.
2. **Matrix multiply.** numpy hands the emission-angle product to the system BLAS. Apple Accelerate, for example, uses fused multiply-add on some rows and not on others. Spectrix uses one fixed order.
3. **Spline solve.** The electron-range spline is solved by LAPACK in scipy and by a direct elimination in Spectrix.

SpekPy's own output therefore varies slightly between machines; Spectrix's does not. The test `golden_bits_across_platforms` pins a digest of one spectrum, HVL and kerma.
