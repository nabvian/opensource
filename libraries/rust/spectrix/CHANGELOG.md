# Changelog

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
