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

**PTB comparison** (IEC RQR2–10 and RQA2–10). Mean |difference| from PTB, worst case in brackets:

| Configuration | HVL1 Al | HVL2 Al | HVL1 Cu | HVL2 Cu | Mean energy |
|---|---|---|---|---|---|
| A. SpekPy 2.5.4, presets as shipped | 0.86% (+1.5%) | 0.31% (−1.0%) | 0.68% (−3.0%) | 1.19% (−2.0%) | 0.68% (−1.7%) |
| B. Spectrix open data, presets as shipped | 0.82% (+1.7%) | 0.46% (−0.9%) | 0.73% (−3.3%) | 1.34% (−2.3%) | 0.52% (−1.7%) |
| C. SpekPy 2.5.4, PTB set-up | 1.12% (+2.3%) | 0.24% (+1.5%) | 0.80% (+5.3%) | 1.12% (+3.6%) | 0.61% (+1.2%) |
| D. Spectrix open data, PTB set-up | 1.07% (+2.5%) | 0.45% (+1.7%) | 0.89% (+5.0%) | 1.24% (+3.2%) | 0.45% (+1.2%) |
| E. D + partial-wave angular emission | 1.12% (+2.5%) | 0.33% (+1.7%) | 0.75% (+4.9%) | 1.11% (+3.1%) | 0.40% (+1.1%) |
| F. E + radiative loss (extended model) | 1.12% (+2.5%) | 0.33% (+1.7%) | 0.75% (+4.9%) | 1.11% (+3.1%) | 0.40% (+1.1%) |

"PTB set-up" adds what the report documents and the presets leave out: the 250 µm Kapton monitor chamber, 50.0 mm Al for RQA10, and, for open data, air at PTB's reference conditions (20 °C, 101.3 kPa, 65 % relative humidity). Configurations A and C run SpekPy's own model and tables, including its NIST-derived bremsstrahlung and air tables.

What the refinements do here:

- **Partial-wave angular emission** brings HVL2 Al, HVL1 Cu, HVL2 Cu and mean energy closer to PTB, and moves HVL1 Al slightly away.
- **Radiative loss** changes air kerma by less than 0.04 % at these energies, below the precision of the table.
- **Anode roughness.** Fitted to all 36 HVL1 values, the layer comes out at 0 µm: PTB's beams are not harder than the model, so there is no roughness to find. The leave-one-out test confirms that the fit does not over-fit; it leaves every prediction unchanged. The fit itself is checked separately: it recovers a known 3 µm layer from synthetic HVLs to within 0.01 µm (test `roughness_fit_recovers_a_known_layer`).

## About the PTB reference values

The reference values come from U. Ankerhold, *Catalogue of X-ray spectra and their characteristic data*, PTB-Bericht Dos-34 (2000), [doi:10.7795/110.20190315B](https://doi.org/10.7795/110.20190315B). They were checked against the report itself.

**How PTB obtained them.** PTB measured pulse-height spectra with a germanium spectrometer at 1.0 m and unfolded them into fluence spectra. HVLs and mean energies were then calculated from these measured spectra, assuming narrow-beam exponential attenuation, the same definition Spectrix uses.

PTB's calculation used their own coefficients: μen/ρ of air from Hubbell, and μ/ρ from the Photcoef program. Spectrix uses EPICS2025, so a small difference between coefficient sets is part of any comparison.

**Reference values.** All 90 values used here (18 qualities × HVL1 Al, HVL2 Al, HVL1 Cu, HVL2 Cu, mean energy) match the report's Table 4.34 exactly.

**Set-up.** The presets match PTB's Tables 2.3 and 2.4 except for two items, which the "PTB set-up" configurations correct:

| Item | PTB report | Presets |
|---|---|---|
| Anode | tungsten, 20° | same |
| Distance | 1.0 m | same (1 m of air) |
| Window | 1.0 mm Be up to 120 kV; 7 mm Be at 150 kV | same |
| Monitor chamber | 250 µm Kapton | missing |
| Total Al filtration, RQR2–10 and RQA2–9 | as tabulated | same |
| Total Al filtration, **RQA10** | **50.0 mm** | **42.5 mm** |
| Air | reference conditions 20 °C, 101.3 kPa, 65 % RH (density 1.1974 × 10⁻³ g/cm³) | dry air |

The filtrations are PTB's own and were not fitted to the results.

RQA10 cannot be settled from the report alone. With 42.5 mm Al every model is low (HVL1 Cu about −3 %); with PTB's 50.0 mm every model is high (about +5 %). PTB's measured values fall between the two. RQR10 and RQA10 are the only qualities measured on PTB's second X-ray unit (420 kV, 7 mm Be window).

**PTB's own uncertainty.** PTB reports the uncertainty components of the HVL rather than one combined value:

| Component | Effect on HVL |
|---|---|
| Low-energy cut-off of the measured spectra | 0.1–1.5% (0.1–0.4% for mean energies above 58 keV) |
| High-energy tail | under 0.5% |
| Tube voltage | negligible at their 10 V accuracy |

The average differences of every model (0.2–1.3 %) are of the same size as these components. The +1.5 % HVL1 Al offset of the RQR qualities is slightly larger and appears in SpekPy and Spectrix alike.

PTB permits copies of the report for personal use only, so it is cited here but not included in this repository.

## Running

Run every command from the repository root. You need:
- the SpekPy data folder (`$SPEKPY_DATA`);
- for the open-data checks, a folder `$OPEN` containing `epics2025/EPDL2025.ALL`, `epics2025/EADL2025.ALL`, `epics2025/EEDL2025.ALL` and `bremslib/BremsLib_v2.0.zip`.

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
