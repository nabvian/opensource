# Spectrix

**X-ray spectrum toolkit in Rust.** Spectrix calculates the photon spectrum of an X-ray tube. It passes the spectrum through filters, then reports the beam quality: half-value layers, air kerma, fluence, mean and effective energy.

It is fast, gives bit-identical results on every platform, and by default runs entirely on current, openly licensed physics data.

---

## What it is

Spectrix is an independent Rust implementation of the published SpekPy v2 algorithms (Poludniowski, Omar, Bujila and Andreo). It adds an open-data path, built on newer libraries:

- **Bremsstrahlung:** BremsLib v2.0.8 (2025), a partial-wave cross-section library.
- **Photon and atomic data:** EPICS2025, the photon and atomic data of ENDF/B-VIII.1.
- **Kerma coefficients:** μen/ρ for air and water, computed from EPICS2025.

What it does:

| Step | What Spectrix does |
|---|---|
| **Generate** | Bremsstrahlung and characteristic emission from W, Mo, Rh, Cr, Cu, Ag and Au anodes. Reflection or transmission targets, any anode angle, bin widths down to fractions of a keV. Evaluated at any point in the field, including the heel effect. |
| **Filter** | Any number of layers of any material, with the obliquity of the ray taken into account. |
| **Characterise** | Fluence, energy fluence, air and water kerma, mean energy, effective energy, HVL1, HVL2, homogeneity coefficient, and the filter thickness needed for a target kerma fraction or HVL. |
| **Normalise** | Scale the spectrum to a reference air kerma or fluence. |
| **Output** | Per keV or per bin, fluence or energy fluence, staircase edges, optional Gaussian energy blurring. |
| **Presets** | Beam qualities such as IEC RQR, RQA and RQT, and ISO N, L, H and W. |
| **Files** | Import measured spectra, export spectra, save and reload complete set-ups, define materials by chemical formula. |

## Who it is for

- Medical physicists and QA engineers checking beam quality, HVL and output of diagnostic X-ray units.
- X-ray equipment and detector developers who need tube spectra inside their own software.
- Researchers and educators in radiation physics who want a fast, reproducible spectrum model.
- Anyone who needs SpekPy-style calculations from Rust, without Python.

Spectrix is a calculation tool for engineering and research. It is **not a medical device**. It must not be used for diagnosis, treatment or any decision about an individual patient.

## Accuracy

**Against measured reference beams.** Spectrix was compared with the PTB catalogue of IEC reference beams, RQR2–10 and RQA2–10 (Ankerhold, PTB-Dos-34, 2000, [doi:10.7795/110.20190315B](https://doi.org/10.7795/110.20190315B)). PTB's values come from spectra measured with a germanium spectrometer. Both models were given PTB's documented set-up: 20° tungsten anode, Be window, 250 µm Kapton monitor chamber, the filtration of PTB's Table 2.4, and 1 m of air. Mean |difference| from PTB, with the worst case in brackets:

| | HVL1 Al | HVL2 Al | HVL1 Cu | HVL2 Cu | Mean energy |
|---|---|---|---|---|---|
| SpekPy 2.5.4 (its own model and tables, dry air) | 1.12% (+2.3%) | **0.24%** (+1.5%) | 0.80% (+5.3%) | 1.12% (+3.6%) | 0.61% (+1.2%) |
| Spectrix, open data, air at PTB's conditions | **1.07%** (+2.5%) | 0.45% (+1.7%) | 0.89% (+5.0%) | 1.24% (+3.2%) | 0.45% (+1.2%) |
| Spectrix, extended model (`Refinements::extended()`) | 1.12% (+2.5%) | 0.33% (+1.7%) | **0.75%** (+4.9%) | **1.11%** (+3.1%) | **0.40%** (+1.1%) |

What this shows:

- On open data alone, Spectrix is as accurate as SpekPy with its NIST-derived and PENELOPE tables.
- The extended model is the closest of the three for HVL1 Cu, HVL2 Cu and mean energy. SpekPy is closest for HVL2 Al.
- Every model shows the same pattern: HVL1 Al about 1.5 % high for the RQR beams, and the RQA10 HVLs about 5 % high. Because the pattern is shared, it does not come from the physics that differs between them. It lies in what they have in common (the electron model), in the set-up, or in PTB's analysis. For RQA10, PTB's Table 2.4 gives 50 mm Al, while the measured HVLs are better matched by the 42.5 mm in SpekPy's preset.
- The differences between models are now smaller than the residual against PTB. Telling them apart further needs measured spectra rather than HVLs.

**Against SpekPy 2.5.4.** Running the same model and the same data, Spectrix reproduces SpekPy to within 6e-13 relative in every spectrum bin, and to within 4e-15 in kerma, fluence, mean energy and HVL. It is about 30 times faster.

Details, per-beam tables, and the anode-roughness leave-one-out test are in [`validation/`](validation/).

## Install

```toml
[dependencies]
spectrix = "0.2"
```

Spectrix has three dependencies: `libm`, `miniz_oxide` and `serde_json`. It runs on any platform with IEEE-754 double precision.

## Data

Spectrix ships no data. Download it once, from the official sources:

| Data | Get it from | Licence | Needed for |
|---|---|---|---|
| **SpekPy data folder** (`spekpy/data`): electron penetration, characteristic emission and shape-function tables, materials, presets | `pip install spekpy==2.5.4`, then use the installed `spekpy/data` folder ([SpekPy](https://bitbucket.org/spekpy/spekpy_release)) | MIT | always |
| **EPICS2025** `EPDL2025.ALL` and `EADL2025.ALL` | https://nuclear.llnl.gov/EPICS/ (ENDF2025 folder) | CC BY 4.0 | open data (default) |
| **BremsLib v2.0.8** `BremsLib_v2.0.zip` (keep it zipped) | https://data.mendeley.com/datasets/6zfsc9xsz8 | CC BY 4.0 | open data (default) |
| **EPICS2025** `EEDL2025.ALL` | https://nuclear.llnl.gov/EPICS/ (ENDF2025 folder) | CC BY 4.0 | only for `radiative_loss` |

Some files in SpekPy's data folder are derived from NIST Standard Reference Data: `tables/advanced/NIST.npz`, `tables/nist_*.dat`, `tables/atwts.dat`, and most `matl_def` compositions. In the default open mode, Spectrix reads none of them. They are used only if you choose SpekPy's own tables or the NIST cross-section (see below). Their use is subject to NIST's terms.

## How to use it

### Quick start

```rust
use spectrix::{Air, Beam, DataDir, Kerma, OpenData, Params};

fn main() -> spectrix::Result<()> {
    let data = DataDir::new("/path/to/spekpy/data")?;
    let open = OpenData::new(
        "/path/to/EPDL2025.ALL",
        "/path/to/EADL2025.ALL",
        "/path/to/BremsLib_v2.0.zip",
        Air::UsStandard1976,
    )?;

    let mut beam = Beam::new(
        data,
        Params { kvp: Some(120.0), th: Some(12.0), open: Some(open), ..Params::default() },
    )?;
    beam.filter("Al", 2.5)?.filter("Cu", 0.1)?;

    let hvl_al = beam.hvl1("Al", Kerma::Air)?;
    let kerma = beam.kerma(false, Kerma::Air);
    let mean = beam.emean();
    let energies = beam.k();
    let fluence = beam.spk();

    println!("{} bins, HVL {hvl_al:.3} mm Al, {kerma:.2} uGy, mean {mean:.1} keV", energies.len());
    println!("peak fluence {:.3e}", fluence.iter().cloned().fold(0.0, f64::max));
    Ok(())
}
```

Load `OpenData` once and share it: it is an `Arc`, and its tables are cached after the first use.

### Tube and geometry: `Params`

| Field | Meaning | Default |
|---|---|---|
| `kvp` | Tube voltage, kV | 100 (W), 30 (others) |
| `th` | Anode angle, degrees | 12 (reflection), −90 (transmission) |
| `targ` | Anode material: `Target::W`, `Mo`, `Rh`, `Cr`, `Cu`, `Ag`, `Au` | `W` |
| `dk` | Energy bin width, keV | 0.5 |
| `shift` | Bin shift as a fraction of `dk`, −0.5 to 0.5 | 0 |
| `physics` | `Casim`, `Kqp`, `Sim`, `Uni`, `Diff`, `Classical` | `Casim` (reflection), `Kqp` (transmission) |
| `trans`, `thick` | Transmission target and its thickness in µm | reflection |
| `geometry` | Point of interest `x`, `y`, `z` in cm; `mas`; `brem`, `char`, `obli` switches | (0, 0, 100), 1 mAs, all on |
| `tables` | `Tables::Open` or `Tables::SpekPy` | `Open` |
| `open` | The `OpenData` to use in open mode | required in open mode |
| `brem_source` | `BremsLib`, `Nist` or `Classical` | `BremsLib` in open mode |

Valid kVp ranges are 10–500 kV for W and 10–50 kV for the other anodes. Inputs outside the valid range are refused with `Error::Input`; nothing is extrapolated.

### Filters and materials

```rust
beam.filter("Al", 2.5)?;
beam.multi_filter(&[("Be".into(), 0.8), ("Cu".into(), 0.2)])?;
beam.add_material("My alloy", Material { density: 2.8, elements: vec![(13, 0.95), (12, 0.05)] });
beam.filter("My alloy", 1.0)?;
beam.clear_filters();
```

Thicknesses are in mm. Element materials such as `"Al"`, `"Cu"` and `"Be"` come from the SpekPy data folder. Any other material can be added with its density in g/cm³ and its composition as (Z, mass fraction) pairs.

### Results

| Method | Returns |
|---|---|
| `k()`, `spk()` | Bin energies (keV) and fluence per keV per cm² at the point of interest |
| `spectrum(&SpectrumOptions)` | Spectrum as fluence or energy fluence, per keV or per bin, optional edges and blurring |
| `flu()`, `eflu()` | Fluence and energy fluence |
| `kerma(per_mas, Kerma::Air or Kerma::Water)` | Kerma in µGy |
| `emean()`, `eeff(matl, to)` | Mean energy; effective energy for a material |
| `hvl1`, `hvl2`, `hc` | First and second half-value layer in mm, and homogeneity coefficient |
| `matl_for_fraction`, `matl_for_hvl` | Filter thickness for a target kerma fraction or HVL |
| `set_ref_kerma`, `set_ref_flu` | Normalise to a reference kerma or fluence |
| `std_results(to)` | All standard results in one call |
| `spk_at(&Geometry)`, `spectrum_at` | Results at another point in the field |

### Presets

```rust
let base = Params { open: Some(open.clone()), ..Params::default() };
let (mut beam, preset) = Beam::from_preset(data.clone(), "PTB_IEC_RQA9", base)?;
println!("HVL1 {:.3} mm Al, PTB reference values {:?}", beam.hvl1("Al", Kerma::Air)?, preset.reference);
```

In open mode, a preset's air layer uses the open U.S. Standard Atmosphere 1976 air composition.

### Materials from a chemical formula

```rust
let pmma = open.material_from_formula("C5H8O2", 1.19)?;
beam.add_material("PMMA", pmma.clone());
beam.filter("PMMA", 100.0)?;
data.save_material("PMMA", &pmma, Some("Lucite"))?;
```

Atomic masses come from EPICS2025. `Material::from_formula(formula, density, atomic_mass)` accepts your own atomic masses instead. `save_material` writes a `.comp` file into the data folder's `matl_usr`, where any later beam finds it by name.

### Measured or external spectra

```rust
let base = Params { open: Some(open.clone()), ..Params::default() };
let mut measured = Beam::from_spectrum_file(data.clone(), "measured.txt", None, 100.0, 1.0, base)?;
measured.filter("Al", 1.0)?;
println!("HVL1 of the measured beam: {:.3} mm Al", measured.hvl1("Al", Kerma::Air)?);
```

The file holds two or three columns: energy (keV), fluence per keV per cm², and optionally its characteristic part. Lines starting with `#` are skipped. Give the delimiter as `Some(';')`, or `None` for whitespace, plus the distance (cm) and mAs at which the spectrum was measured. Energies at or below 1 keV are ignored.

### Exporting spectra and saving states

```rust
beam.export_spectrum("rqa9.spk", ";", Some("RQA9, open data"))?;
beam.save_state("rqa9.state", Some("chest set-up"))?;
let again = Beam::load_state(data.clone(), "rqa9.state", Some(open.clone()))?;
```

The export holds a `#` header listing every input and the standard results, then three columns: energy, total fluence and characteristic fluence. Spectrix can read the file straight back, and it follows SpekPy's export layout.

A state file stores the tube, the data mode, the geometry, the filters, any custom materials and the reference normalisation, in SpekPy's `.state` JSON layout. Loading it rebuilds a bit-identical beam.

### Beyond SpekPy: the extended model

```rust
use spectrix::{Air, AirConditions, Beam, DataDir, Kerma, OpenData, Params, Refinements, Tolerances};

fn main() -> spectrix::Result<()> {
    let data = DataDir::new("/path/to/spekpy/data")?;
    let open = OpenData::with_electrons(
        "/path/to/EPDL2025.ALL",
        "/path/to/EADL2025.ALL",
        "/path/to/EEDL2025.ALL",
        "/path/to/BremsLib_v2.0.zip",
        Air::Conditions(AirConditions { temperature_c: 22.0, pressure_kpa: 99.8, relative_humidity: 0.45 }),
    )?;
    let params = Params {
        kvp: Some(80.0),
        th: Some(12.0),
        open: Some(open),
        refine: Refinements { anode_roughness_um: 1.5, ..Refinements::extended() },
        ..Params::default()
    };
    let mut beam = Beam::new(data, params)?;
    beam.filter("Al", 2.5)?;
    let hvl = beam.hvl1("Al", Kerma::Air)?;
    let u = beam.uncertainty(&Tolerances {
        kvp_kv: 1.0,
        anode_angle_deg: 0.5,
        filter_relative: 0.02,
        anode_roughness_um: 0.5,
    })?;
    println!("HVL1 {hvl:.3} ± {:.3} mm Al", u.hvl_1_al.standard_uncertainty);
    for (source, c) in &u.hvl_1_al.contributions {
        println!("  {source}: {c:+.4} mm");
    }
    Ok(())
}
```

| Option | What it does |
|---|---|
| `Refinements::angular = Angular::PartialWave` | Bremsstrahlung angular distributions from BremsLib's partial-wave doubly differential cross-sections for the target element, in place of SpekPy's analytic shape |
| `Refinements::anode_roughness_um` | An equivalent target-material layer on the anode surface, crossed along each photon's oblique escape path, for rough or aged anodes. `Beam::set_anode_roughness` changes it without rebuilding the beam |
| `fit_anode_roughness(data, &[HvlMeasurement], max_um)` | Fits the roughness layer to your own measured HVLs |
| `Refinements::radiative_loss` | Includes the energy that secondary electrons re-radiate (the g factor) in μen/ρ, computed from EEDL2025 stopping powers. Needs `OpenData::with_electrons` |
| `Air::Conditions` | Air at a measured temperature, pressure and humidity, in place of standard dry air |
| `Beam::uncertainty(&Tolerances)` | Standard uncertainty of air kerma, HVL1 Al, HVL1 Cu and mean energy from tolerances on kVp, anode angle, filter thickness and roughness, with each contribution listed |
| `OpenData::stopping_power`, `radiative_yield` | Electron collision and radiative stopping powers and radiation yield, for any element or material |

All options are off by default, and with them off the results are unchanged. `Refinements::extended()` turns on the partial-wave distributions and the radiative loss.

### SpekPy's own tables and NIST data (optional)

To reproduce SpekPy exactly, set `tables: Tables::SpekPy`. Spectrix then uses SpekPy's attenuation, kerma and line tables. With `brem_source: Some(BremSource::Nist)`, or SpekPy's default physics, it also uses SpekPy's NIST-derived bremsstrahlung table. Only choose this if your use of those files is permitted under NIST's terms.

## Spectrix and SpekPy

By default Spectrix uses the physics model published for SpekPy v2: the same electron Monte Carlo tables, the same angular shape functions, the same integration scheme. On top of that it adds newer open data, optional physics refinements, uncertainty propagation, and bit-level reproducibility.

**What Spectrix adds**

| | SpekPy 2.5.4 | Spectrix |
|---|---|---|
| Bremsstrahlung cross-section | Seltzer–Berger tables (1985–86), NIST-derived | BremsLib v2.0.8 (2025), relativistic partial-wave calculation, CC BY 4.0 |
| Photon attenuation and atomic data | PENELOPE-derived and NIST tables | EPICS2025, the official ENDF/B-VIII.1 photon and atomic data, CC BY 4.0, Z = 1–100 |
| μen/ρ (kerma) | Fixed tables for air and water | Computed from EPICS2025 for air, water or **any material you define** (`OpenData::muen_composition`) |
| Air composition and density | NIST-derived dry air | U.S. Standard Atmosphere 1976 (public domain) |
| Licence of everything used by default | Includes NIST Standard Reference Data, which needs NIST permission to store or redistribute | MIT code plus CC BY 4.0 and public-domain data: can be used and redistributed with attribution |
| Reproducibility | Results depend on the numpy, BLAS and libm build: the last bits differ between machines | Bit-identical on every platform, pinned by a test |
| Speed | — | About 30 times faster on the validation suite (0.7 s vs 19.4 s); one HVL in about 14 µs |
| Runtime | Python, numpy, scipy | One Rust library, three small dependencies, no Python |
| Bremsstrahlung angular distribution | Analytic (1 − β cos θ)⁻² or Kissel–Quarles–Pratt tables | Also BremsLib partial-wave doubly differential cross-sections, per element (`Angular::PartialWave`) |
| Rough or aged anodes | Not modelled | Surface layer on the escape path, with calibration to measured HVLs |
| Air | Fixed dry-air composition and density | Any temperature, pressure and humidity |
| Radiative loss g in μen/ρ | Taken from fixed tables | Computed from EEDL2025 electron stopping powers, for any material |
| Uncertainty of results | Not provided | Kerma, HVL and mean-energy uncertainties from input tolerances, with each contribution listed |
| Validation published with the code | SpekPy has its own validation papers | Bit-level comparison with SpekPy, plus comparison with the measured PTB catalogue, both reproducible from this repository |

**What SpekPy has that Spectrix does not**

- The legacy `spekpy-v1` and SpekCalc models. They depend on NIST-derived tables and are superseded by the v2 models.

## Determinism and speed

- **Same input, same bits on every platform.** Elementary functions come from pure-Rust `libm`, summation order is fixed, and there is no fused multiply-add. Threads only split independent energy bins, so the thread count never changes a result.
- **Speed**, on an Apple M5 Pro:

  | Task | Time |
  |---|---|
  | Building a beam | 20–70 ms |
  | An HVL | about 14 µs |
  | Compiling from scratch | about 8 s |

## Not included

SpekPy's legacy `spekpy-v1` and SpekCalc models, which are refused with `Error::Unsupported`. A saved state that names one of them, such as SpekPy's own preset files, is refused the same way; use `Beam::from_preset` for presets instead.

## Testing

```bash
SPEKPY_DATA=/abs/path/to/spekpy/data SPECTRIX_OPEN_DATA=/abs/path/to/open-data cargo test --release
```

`SPECTRIX_OPEN_DATA` points to a folder containing `epics2025/EPDL2025.ALL`, `epics2025/EADL2025.ALL`, `epics2025/EEDL2025.ALL` and `bremslib/BremsLib_v2.0.zip`. Tests whose data is missing are skipped.

## Licence

Spectrix is released under the **MIT licence** (see [`LICENSE`](LICENSE)). It includes the copyright notice of SpekPy, © 2019 Robert Bujila and Gavin Poludniowski, whose algorithms it implements.

The data has its own licences, which apply whenever you use it:

| Data | Licence | Credit |
|---|---|---|
| EPICS2025 | CC BY 4.0 | D. E. Cullen and C. Mattoon, LLNL, *EPICS2025* (LLNL-TR-2004415) |
| BremsLib v2.0.8 | CC BY 4.0 | A. Poškus, At. Data Nucl. Data Tables 166 (2025) 101734, doi:10.17632/6zfsc9xsz8.9 |
| SpekPy data | MIT | SpekPy, Bujila and Poludniowski |
| U.S. Standard Atmosphere 1976 (air composition, built into the code) | Public domain | NOAA-S/T 76-1562 |
| IAPWS SR1-86(1992) (vapour-pressure equation, built into the code) | Unrestricted publication | IAPWS, *Revised Supplementary Release on Saturation Properties of Ordinary Water Substance* (1992) |

## Citing

If you publish results obtained with Spectrix, please cite the papers behind the models and the data:

- G. Poludniowski, A. Omar, R. Bujila, P. Andreo, *SpekPy v2.0 — a software toolkit for modeling x-ray tube spectra*, Med. Phys. (2021), doi:10.1002/mp.14945
- A. Omar, P. Andreo, G. Poludniowski, Med. Phys. 47 (2020) 4763–4774 and 4005–4019
- A. Omar, P. Andreo, G. Poludniowski, Nucl. Instrum. Methods B 437 (2018) 36–47
- A. Poškus, At. Data Nucl. Data Tables 166 (2025) 101734
- EPICS2025, LLNL-TR-2004415 (2025)
