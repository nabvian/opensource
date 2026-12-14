# Changelog

## 0.2.0

Physics beyond SpekPy's model, all opt-in through `Params::refine` (`Refinements`). With the defaults, results are unchanged and the SpekPy-compatible mode still matches SpekPy 2.5.4.

- **Partial-wave angular emission** (`Angular::PartialWave`): bremsstrahlung angular distributions from BremsLib v2.0.8's doubly differential cross-sections, folded with the electron angular distributions.
- **Anode roughness** (`anode_roughness_um`, `Beam::set_anode_roughness`): an equivalent target-material surface layer crossed along each photon's escape path. `fit_anode_roughness` calibrates it to measured HVLs.
- **Radiative loss in μen/ρ** (`radiative_loss`): the radiation yield of secondary electrons, from electron stopping powers computed from EEDL2025 (`OpenData::with_electrons`, `stopping_power`, `radiative_yield`).
- **Air at measured conditions** (`Air::Conditions`): temperature, pressure and relative humidity, with the IAPWS SR1-86(1992) saturation vapour pressure.
- **Uncertainty propagation** (`Beam::uncertainty`, `Tolerances`): standard uncertainties of air kerma, HVL1 Al, HVL1 Cu and mean energy from tolerances on tube voltage, anode angle, filter thickness and anode roughness.
- **Determinism:** the open-data path now uses pure-Rust `libm` for every logarithm and exponential, as the SpekPy-compatible path already did.
- **Validation:** the PTB comparison now covers SpekPy itself, PTB's documented set-up (Kapton monitor chamber, RQA10 filtration, reference air conditions), each refinement, and a leave-one-out test of the roughness calibration.

## 0.1.0

First release.

- **Model:** the SpekPy v2 physics models (`casim`, `kqp`, `sim`, `uni`, `diff`, `classical`) for W, Mo, Rh, Cr, Cu, Ag and Au anodes, reflection and transmission targets.
- **Open data by default:**
  - BremsLib v2.0.8 bremsstrahlung cross-sections;
  - EPICS2025 photon and atomic data;
  - air and water μen/ρ computed from EPICS2025;
  - U.S. Standard Atmosphere 1976 dry air.
- **Optional SpekPy compatibility:** `Tables::SpekPy` uses SpekPy's own tables, including its NIST-derived bremsstrahlung table when selected. In this mode Spectrix matches SpekPy 2.5.4 to within 6e-13 per spectrum bin.
- **Beam quality:** filtration, fluence, kerma, mean and effective energy, HVL1, HVL2, homogeneity coefficient, required filter thickness, reference normalisation, beam-quality presets.
- **Files:** import measured or external spectra (`Beam::from_spectrum_file`); export spectra (`export_spectrum`); save and load states in SpekPy's `.state` layout (`save_state`, `load_state`); define materials from a chemical formula (`Material::from_formula`, `OpenData::material_from_formula`) and save them (`DataDir::save_material`).
- **Determinism:** bit-identical results across platforms.
