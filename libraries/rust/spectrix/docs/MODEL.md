# Spectrix model

This document describes how Spectrix produces its results: the physics, the data, and the numerical choices.

## 1. Energy grid

The tube voltage E0 (kV) is also the incident electron energy (keV). With bin width dk and bin shift s, Spectrix uses

N = ⌊(E0 − dk + s·dk − 1 + 10⁻⁶) / dk⌋ + 1

bins. Their centres run evenly from E0 − dk(N − ½) to E0 − dk/2, then shifted by s·dk.

## 2. Electrons in the target

Electron behaviour in the anode comes from the Monte Carlo tables of Omar, Andreo and Poludniowski, distributed with SpekPy:

- N_E(E, x): electron fluence, differential in energy, at depth x;
- p_Ω(θ_e, E, x): angular distribution of the electrons.

Each table file covers two incident energies. Values are linearly interpolated in energy, depth and angle, then N_E is renormalised to the interpolated total. Depths are scaled by the CSDA range R(E0), from a quadratic interpolating spline. Targets without their own tables use the nearest tabulated Z (29, 42, 45 or 74).

## 3. Bremsstrahlung

Emission per unit depth, per keV, per steradian:

N(k, x) = ∫ₖ^E0 n · N_E(E, x) · dσ/dk(E, k) · f_Ω(k, E, x) dE

where:

| Symbol | Meaning |
|---|---|
| n | atom density of the target |
| dσ/dk | bremsstrahlung cross-section, differential in photon energy |
| f_Ω | angular shape function S(θ), averaged over the electron directions p_Ω (501 directions on a golden-angle spiral) |

The integral is trapezoidal on a grid of 0.01·E0, with the segment from k up to the first grid point added separately.

**Cross-sections** (`BremSource`):

| Option | Cross-section |
|---|---|
| `BremsLib` (default) | dσ/dk = Z²/k · SDCS(E, k/E) · 10⁻²⁷ cm²/keV. SDCS is the scaled single-differential cross-section of BremsLib v2.0.8, interpolated linearly in k/E within each energy row and linearly in ln E between rows. |
| `Nist` | SpekPy's scaled Seltzer–Berger table: dσ/dk = (Z/β)²/k · χ · 10⁻²⁷. Note χ = β² · SDCS. |
| `Classical` | Kramers: dσ/dk = Z²/(kβ²) · 16π mₑ r_e³ / (3√3 ħ c). |

**Shape functions** (`Physics`):

| Model | Angular shape |
|---|---|
| `Uni` | isotropic, 1/4π |
| `Sim`, `Casim` | (1 − β cos θ)⁻² |
| `Kqp` | Kissel–Quarles–Pratt tables |
| `Diff` | electrons fully diffused, isotropic |

## 4. Characteristic radiation

K, L1, L2 and L3 emission per electron, as a function of depth, comes from the Monte Carlo tables distributed with SpekPy. Each shell's emission is split over its radiative lines by their relative transition probabilities. Each line is attenuated at its own energy and placed in its bin.

In open mode, the edges, line energies and probabilities come from EADL2025. The line energies there are binding-energy differences: for W, Kα2 is 58.116 keV and Kα1 is 59.483 keV.

## 5. From the target to the point of interest

spk(k) = (electrons per mAs) · mAs / r² · exp(−Σ μ_f t_f f_o) · ∫ [N_br(k, x) + N_ch(k, x)] e^(−μ_W(k) x f_t) dx

| Term | Meaning |
|---|---|
| r² | x² + y² + z², the squared distance to the point of interest |
| μ_f t_f | attenuation of each added filter |
| f_o | obliquity factor of the ray through the filter |
| μ_W | attenuation in the target |
| f_t | geometric factor of the escape path from the anode |

Electrons per mAs are taken as 10⁻³ / 1.602 × 10⁻¹⁹.

## 6. Attenuation and kerma coefficients

| Quantity | Open mode | SpekPy mode |
|---|---|---|
| μ/ρ of elements | EPDL2025 total cross-section (lin-lin ENDF interpolation) × N_A / A, with A = AWR × neutron mass | SpekPy `pene_mu` or `nist_mu`, log-log interpolation |
| μ/ρ of mixtures | Σ wᵢ (μ/ρ)ᵢ | same |
| μen/ρ | computed (below) | SpekPy `pene_muen_*` or `nist_muen_*` |

**μen/ρ in open mode:**

μen/ρ = (N_A/A) [ Σ_s σ_s (1 − X_s/E) + σ_inc · T̄/E ]

| Term | Meaning |
|---|---|
| σ_s | photoelectric cross-section of subshell s |
| X_s | mean fluorescence energy escaping after a vacancy in that shell, from the full EADL2025 relaxation cascade |
| T̄/E | mean fraction of the photon energy given to the electron in incoherent scattering: Klein–Nishina × S(x) integrated over angle, with S(x) the EPDL2025 incoherent scattering function |

The radiative loss fraction g is neglected. As a check, the angular integral of Klein–Nishina × S(x) reproduces EPDL2025's own incoherent cross-section to within 0.3%.

**Air** (open mode): dry sea-level air from the U.S. Standard Atmosphere 1976 (Table 3 volume fractions, Table 10 density 1.2250 kg/m³). By mass this is N 0.7552, O 0.2318, Ar 0.0129, C 0.00013.

**Kerma:**

K = 1.6022 × 10⁻⁷ · Σ k · spk(k) · (μen/ρ)(k) · Δk   µGy

with k in keV and μen/ρ in cm²/g.

## 7. Half-value layers and other derived quantities

| Quantity | How it is found |
|---|---|
| HVL1 | Brent minimisation of (½ − K(t)/K(0))² over added thickness t (relative tolerance 1.48 × 10⁻⁸) |
| HVL2 | t(¼) − t(½) |
| Effective energy | bounded minimisation over 1 keV to E0 |
| Filter for a target kerma fraction or HVL | the same Brent search |

## 8. Physical constants

| Constant | Value | Source |
|---|---|---|
| N_A, h, c, e | exact | SI definitions |
| Neutron mass | 1.00866491595 u | CODATA 2018 |
| Classical electron radius | 2.8179403262 × 10⁻¹⁵ m | CODATA 2018 |
| mₑc² | 0.51099895000 MeV | CODATA 2018 |

The SpekPy-compatible path uses the constants exactly as SpekPy does, for example mₑ = 510.9989 keV.

## 9. Numerical determinism

All elementary functions come from pure-Rust `libm`. Every sum follows a fixed order, matching numpy's pairwise and axis-wise reductions in the SpekPy-compatible path. No fused multiply-add is used. Parallel threads each compute whole, independent energy bins.

The same input therefore gives the same bits on every operating system and CPU.

## 10. Extended model

`Params::refine` switches on physics beyond SpekPy's model. Every option is off by default, so the default results are unchanged. All options need open data. `Refinements::extended()` turns on the partial-wave angular distributions and the radiative loss.

### 10.1 Partial-wave angular distributions (`Angular::PartialWave`)

SpekPy's `casim` model uses the shape function (1 − β cos θ)⁻² for the angle between electron and photon directions. The partial-wave option replaces it with the doubly differential cross-sections of BremsLib v2.0.8 (`DDCS` folder), for the target element:

- every incident energy T up to 300 keV, at the 13 tabulated values of k/T, at 0–180° in 1° steps;
- each angular distribution is normalised so that 2π ∫ p(θ) sin θ dθ = 1 (trapezoidal rule);
- values are interpolated linearly in θ, linearly in k/T, and linearly in ln T, clamped at the ends of each grid.

The distribution is folded with the electron angular distributions p_Ω exactly as the Kissel–Quarles–Pratt option is. It works with `casim`, `kqp` and `sim` physics.

### 10.2 Anode surface roughness (`anode_roughness_um`)

An equivalent layer of target material, of thickness d, is added to every photon's escape path. It is crossed along the same oblique path as the target itself, so its effect grows as the take-off angle shrinks, and it varies across the field with the heel effect. This is different from adding a flat tungsten filter, which is crossed at the obliquity of the filter plane.

`fit_anode_roughness` finds d, between 0 and a given limit, that minimises Σ (HVL_model / HVL_measured − 1)² over any number of measured HVLs (bounded scalar minimisation).

### 10.3 Radiative loss in μen/ρ (`radiative_loss`)

μen/ρ = (N_A/A) [ Σ_s σ_s (1 − X_s/E − (E − B_s)/E · Y(E − B_s)) + ∫ dσ_inc · (T/E) · (1 − Y(T)) ]

| Term | Meaning |
|---|---|
| B_s | binding energy of subshell s (EADL2025) |
| Y(T) | radiation yield of an electron of energy T in the medium: (1/T) ∫ S_rad/(S_col + S_rad) dT′ |
| dσ_inc | Klein–Nishina × S(x), integrated over angle with T the electron energy at each angle |

Stopping powers come from EEDL2025 (MF23 cross-sections, MF26 energy losses):

- S_rad = n σ_brem · ΔE_brem (MT 527);
- S_col = n [σ_exc · ΔE_exc (MT 528) + Σ_i σ_i (B_i + Ē′_i) (MT 534–572)], with Ē′_i the mean secondary-electron energy of each subshell spectrum.

Below 12 eV EEDL has no collision loss, so the integral for Y starts at 100 eV, where S_rad/S_col is about 10⁻⁶. Auger electrons are not followed. The μen/ρ model does not include pair production and is valid only below 1.022 MeV.

Checks: water collision stopping power 4.12 MeV cm²/g at 100 keV and 1.83 at 1 MeV; water radiation yield 3.7 × 10⁻³ at 1 MeV; g for air 2–4 × 10⁻⁴ from 30 to 150 keV and 1.65 × 10⁻³ at 662 keV.

### 10.4 Air at measured conditions (`Air::Conditions`)

Dry air keeps the U.S. Standard Atmosphere 1976 composition. Density follows the ideal-gas law from the standard's sea-level point (1.2250 kg/m³ at 101 325 Pa and 288.15 K, Table 2). Water vapour is added at partial pressure p_v = RH · p_sat(T). p_sat comes from IAPWS SR1-86(1992), the revised supplementary release on saturation properties of ordinary water substance (equation 1), valid from 273.16 K to 647.096 K. At PTB's reference conditions (20 °C, 101.3 kPa, 65 %), the computed density agrees with PTB's stated 1.1974 × 10⁻³ g/cm³ to better than 0.1 %.

### 10.5 Uncertainty propagation (`Beam::uncertainty`)

For given standard uncertainties of tube voltage, anode angle, filter thicknesses (relative) and anode roughness, Spectrix rebuilds the beam with each input moved up and down by its uncertainty. It reports each contribution as half the central difference and combines them in quadrature, for air kerma, HVL1 Al, HVL1 Cu and mean energy.

The data libraries do not give physics uncertainties: BremsLib lists only its numerical uncertainty (10⁻⁵ to 10⁻³), and EPICS2025 gives none. Data uncertainty is therefore not included.

## 11. Known limitations

- **Low-energy absorption.** EPICS2025 and PENELOPE photoabsorption differ by about 2.5% below 30 keV in air and water. This shows up as a +1 to +1.7% HVL1 Al offset in the softest beams (IEC RQR) against the PTB catalogue.
- **Line energies.** EADL line energies are binding-energy differences, about 0.1–0.2 keV above measured K lines for W.
- **Radiative loss.** Without `radiative_loss`, g is not included in μen/ρ. Below 150 keV it changes air kerma by less than 0.04%.
- **Not ported.** SpekPy's legacy v1 and SpekCalc models.
