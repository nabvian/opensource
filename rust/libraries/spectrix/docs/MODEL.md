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

## 10. Known limitations

- **Low-energy absorption.** EPICS2025 and PENELOPE photoabsorption differ by about 2.5% below 30 keV in air and water. This shows up as a +1 to +1.7% HVL1 Al offset in the softest beams (IEC RQR) against the PTB catalogue.
- **Line energies.** EADL line energies are binding-energy differences, about 0.1–0.2 keV above measured K lines for W.
- **Radiative loss.** The radiative loss fraction g is not included in μen/ρ.
- **Not ported.** SpekPy's legacy v1 and SpekCalc models.
