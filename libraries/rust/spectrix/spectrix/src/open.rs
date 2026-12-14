use crate::endf::{Endf, Subshell, Tab1};
use crate::error::{Error, Result};
use crate::math;
use crate::numeric;
use crate::tables::Material;
use crate::zip::Archive;
use std::collections::HashMap;
use std::path::Path;
use std::sync::{Arc, Mutex};

pub const AVOGADRO: f64 = 6.02214076e23;
pub const NEUTRON_MASS_U: f64 = 1.00866491595;
pub const ELECTRON_RADIUS_CM: f64 = 2.8179403262e-13;
pub const ELECTRON_REST_EV: f64 = 510998.95;
pub const HC_EV_ANGSTROM: f64 = 6.62607015e-34 * 299792458.0 / 1.602176634e-19 * 1e10;
const BARN_CM2: f64 = 1e-24;
const INC_GRID: usize = 241;
const INC_STEPS: usize = 4000;

pub const US_STANDARD_1976_SEA_LEVEL_DENSITY: f64 = 1.2250e-3;
pub const US_STANDARD_1976_SEA_LEVEL_PRESSURE_PA: f64 = 101325.0;
pub const US_STANDARD_1976_SEA_LEVEL_TEMPERATURE_K: f64 = 288.15;
const KELVIN_OFFSET: f64 = 273.15;
const IAPWS_TC_K: f64 = 647.096;
const IAPWS_PC_PA: f64 = 22.064e6;
const IAPWS_TRIPLE_K: f64 = 273.16;
const IAPWS_A: [f64; 6] = [
    -7.85951783,
    1.84408259,
    -11.7866497,
    22.6807411,
    -15.9618719,
    1.80122502,
];
const DDCS_MAX_T_MEV: f64 = 0.3;
const YIELD_GRID: usize = 241;
const YIELD_LO_EV: f64 = 1e2;
const YIELD_HI_EV: f64 = 1e7;
const DDCS_ANGLES: usize = 181;

pub const US_STANDARD_1976_DRY_AIR: &[(&[(u32, f64)], f64)] = &[
    (&[(7, 2.0)], 0.78084),
    (&[(8, 2.0)], 0.209476),
    (&[(18, 1.0)], 0.00934),
    (&[(6, 1.0), (8, 2.0)], 0.000314),
    (&[(10, 1.0)], 0.00001818),
    (&[(2, 1.0)], 0.00000524),
    (&[(36, 1.0)], 0.00000114),
    (&[(54, 1.0)], 0.000000087),
    (&[(6, 1.0), (1, 4.0)], 0.000002),
    (&[(1, 2.0)], 0.0000005),
];

#[derive(Clone, Debug)]
pub enum Air {
    UsStandard1976,
    Conditions(AirConditions),
    SpekPyTable,
    Custom(Material),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AirConditions {
    pub temperature_c: f64,
    pub pressure_kpa: f64,
    pub relative_humidity: f64,
}

impl Default for AirConditions {
    fn default() -> Self {
        Self {
            temperature_c: 20.0,
            pressure_kpa: 101.325,
            relative_humidity: 0.0,
        }
    }
}

pub fn saturation_vapour_pressure_pa(temperature_k: f64) -> Result<f64> {
    if !(IAPWS_TRIPLE_K..=IAPWS_TC_K).contains(&temperature_k) {
        return Err(Error::input(format!(
            "temperature {temperature_k} K outside 273.16 to 647.096 K for the vapour-pressure equation"
        )));
    }
    let tau = 1.0 - temperature_k / IAPWS_TC_K;
    let a = IAPWS_A;
    let poly = a[0] * tau
        + a[1] * math::pow(tau, 1.5)
        + a[2] * math::pow(tau, 3.0)
        + a[3] * math::pow(tau, 3.5)
        + a[4] * math::pow(tau, 4.0)
        + a[5] * math::pow(tau, 7.5);
    Ok(IAPWS_PC_PA * math::exp(IAPWS_TC_K / temperature_k * poly))
}

#[derive(Clone, Debug)]
pub struct AngularTable {
    ln_t: Vec<f64>,
    u: Vec<Vec<f64>>,
    pdf: Vec<Vec<Vec<f64>>>,
}

impl AngularTable {
    fn at_row(&self, r: usize, theta_deg: f64, u: f64) -> f64 {
        let g = &self.u[r];
        let u = u.clamp(g[0], g[g.len() - 1]);
        let j = (g.partition_point(|&v| v <= u).max(1) - 1).min(g.len() - 2);
        let w = (u - g[j]) / (g[j + 1] - g[j]);
        let th = theta_deg.clamp(0.0, 180.0);
        let i = (th.floor() as usize).min(DDCS_ANGLES - 2);
        let f = th - i as f64;
        let at = |p: &[f64]| p[i] + f * (p[i + 1] - p[i]);
        let a = at(&self.pdf[r][j]);
        a + w * (at(&self.pdf[r][j + 1]) - a)
    }

    pub fn eval(&self, theta_deg: f64, u: f64, t_kev: f64) -> f64 {
        let n = self.ln_t.len();
        let x = math::ln(t_kev);
        if n == 1 || x <= self.ln_t[0] {
            return self.at_row(0, theta_deg, u);
        }
        if x >= self.ln_t[n - 1] {
            return self.at_row(n - 1, theta_deg, u);
        }
        let r = (self.ln_t.partition_point(|&v| v <= x).max(1) - 1).min(n - 2);
        let w = (x - self.ln_t[r]) / (self.ln_t[r + 1] - self.ln_t[r]);
        let a = self.at_row(r, theta_deg, u);
        a + w * (self.at_row(r + 1, theta_deg, u) - a)
    }

    fn parse_pdf(text: &str, path: &Path, name: &str) -> Result<Vec<f64>> {
        let mut theta = Vec::with_capacity(DDCS_ANGLES);
        let mut v = Vec::with_capacity(DDCS_ANGLES);
        for line in text.lines().skip(1) {
            let mut it = line.split_whitespace().map(|x| x.parse::<f64>());
            if let (Some(Ok(t)), Some(Ok(d))) = (it.next(), it.next()) {
                theta.push(t);
                v.push(d);
            }
        }
        if v.len() != DDCS_ANGLES || theta.iter().enumerate().any(|(i, &t)| t != i as f64) {
            return Err(Error::format(
                path,
                &format!("{name}: expected angles 0 to 180 degrees in 1-degree steps"),
            ));
        }
        let h = std::f64::consts::PI / 180.0;
        let integral: f64 = (0..DDCS_ANGLES - 1)
            .map(|i| {
                let (a, b) = (i as f64 * h, (i + 1) as f64 * h);
                0.5 * h * (v[i] * math::sin(a) + v[i + 1] * math::sin(b))
            })
            .sum::<f64>()
            * 2.0
            * std::f64::consts::PI;
        if !(integral > 0.0) {
            return Err(Error::format(path, &format!("{name}: empty distribution")));
        }
        Ok(v.into_iter().map(|d| d / integral).collect())
    }
}

pub struct Element {
    pub z: u32,
    pub atomic_mass: f64,
    total: Tab1,
    coherent: Tab1,
    incoherent: Tab1,
    photo_shells: Vec<(u32, Tab1)>,
    fluorescence_ev: HashMap<u32, f64>,
    inc_ln_e: Vec<f64>,
    inc_transfer: Vec<f64>,
    s_fn: Tab1,
    pub subshells: Vec<Subshell>,
}

impl Element {
    fn per_gram(&self) -> f64 {
        AVOGADRO / self.atomic_mass * BARN_CM2
    }

    pub fn mu_over_rho(&self, k_kev: f64, rayleigh: bool) -> f64 {
        let e = k_kev * 1e3;
        let s = if rayleigh {
            self.total.eval(e)
        } else {
            self.total.eval(e) - self.coherent.eval(e)
        };
        s * self.per_gram()
    }

    pub fn incoherent_transfer_fraction(&self, k_kev: f64) -> f64 {
        let x = math::ln(k_kev * 1e3);
        let g = &self.inc_ln_e;
        if x <= g[0] {
            return self.inc_transfer[0];
        }
        if x >= g[g.len() - 1] {
            return self.inc_transfer[g.len() - 1];
        }
        let i = g.partition_point(|&v| v <= x) - 1;
        let t = (x - g[i]) / (g[i + 1] - g[i]);
        self.inc_transfer[i] + t * (self.inc_transfer[i + 1] - self.inc_transfer[i])
    }

    pub fn muen_over_rho(&self, k_kev: f64) -> f64 {
        let e = k_kev * 1e3;
        let pe: f64 = self
            .photo_shells
            .iter()
            .map(|(id, t)| {
                t.eval(e) * (1.0 - self.fluorescence_ev.get(id).copied().unwrap_or(0.0) / e)
            })
            .sum();
        let inc = self.incoherent.eval(e) * self.incoherent_transfer_fraction(k_kev);
        (pe + inc) * self.per_gram()
    }

    pub fn muen_over_rho_radiative(&self, k_kev: f64, y: &RadiativeYield) -> f64 {
        let e = k_kev * 1e3;
        let pe: f64 = self
            .photo_shells
            .iter()
            .map(|(id, t)| {
                let b = self
                    .subshells
                    .iter()
                    .find(|s| s.id == *id)
                    .map_or(0.0, |s| s.binding_ev);
                let x = self.fluorescence_ev.get(id).copied().unwrap_or(0.0);
                let te = (e - b).max(0.0);
                t.eval(e) * (1.0 - x / e - te / e * y.at(te))
            })
            .sum();
        let (tot, kept) = incoherent_yield_integrals(e, &self.s_fn, y);
        let frac = if tot > 0.0 { kept / tot } else { 0.0 };
        let inc = self.incoherent.eval(e) * frac;
        (pe + inc) * self.per_gram()
    }

    pub fn incoherent_check(&self, k_kev: f64, s_fn: &Tab1) -> (f64, f64) {
        let e = k_kev * 1e3;
        (incoherent_integrals(e, s_fn).0, self.incoherent.eval(e))
    }
}

fn klein_nishina_s(e_ev: f64, mu: f64, s_fn: &Tab1) -> (f64, f64) {
    let kappa = e_ev / ELECTRON_REST_EV;
    let ratio = 1.0 / (1.0 + kappa * (1.0 - mu));
    let sin2 = 1.0 - mu * mu;
    let kn = 0.5
        * ELECTRON_RADIUS_CM
        * ELECTRON_RADIUS_CM
        * ratio
        * ratio
        * (ratio + 1.0 / ratio - sin2);
    let x = e_ev / HC_EV_ANGSTROM * math::sqrt(((1.0 - mu) / 2.0).max(0.0));
    let w = kn * s_fn.eval(x) * 2.0 * std::f64::consts::PI;
    (w, w * (1.0 - ratio))
}

fn incoherent_integrals(e_ev: f64, s_fn: &Tab1) -> (f64, f64) {
    let h = 2.0 / INC_STEPS as f64;
    let mut total = 0.0;
    let mut transfer = 0.0;
    for i in 0..=INC_STEPS {
        let mu = -1.0 + h * i as f64;
        let c = if i == 0 || i == INC_STEPS {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let (a, b) = klein_nishina_s(e_ev, mu, s_fn);
        total += c * a;
        transfer += c * b;
    }
    (total * h / 3.0 / BARN_CM2, transfer * h / 3.0 / BARN_CM2)
}

fn incoherent_yield_integrals(e_ev: f64, s_fn: &Tab1, y: &RadiativeYield) -> (f64, f64) {
    let h = 2.0 / INC_STEPS as f64;
    let mut total = 0.0;
    let mut kept = 0.0;
    for i in 0..=INC_STEPS {
        let mu = -1.0 + h * i as f64;
        let c = if i == 0 || i == INC_STEPS {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let (a, b) = klein_nishina_s(e_ev, mu, s_fn);
        let t = e_ev * if a > 0.0 { b / a } else { 0.0 };
        total += c * a;
        kept += c * b * (1.0 - y.at(t));
    }
    (total, kept)
}

#[derive(Clone, Debug)]
pub struct RadiativeYield {
    ln_t: Vec<f64>,
    y: Vec<f64>,
}

impl RadiativeYield {
    pub fn at(&self, t_ev: f64) -> f64 {
        if !(t_ev > 0.0) {
            return 0.0;
        }
        let x = math::ln(t_ev);
        let n = self.ln_t.len();
        if x <= self.ln_t[0] {
            return 0.0;
        }
        if x >= self.ln_t[n - 1] {
            return self.y[n - 1];
        }
        let i = self.ln_t.partition_point(|&v| v <= x) - 1;
        let w = (x - self.ln_t[i]) / (self.ln_t[i + 1] - self.ln_t[i]);
        self.y[i] + w * (self.y[i + 1] - self.y[i])
    }
}

#[derive(Clone, Debug)]
pub struct StoppingPower {
    pub t_ev: Vec<f64>,
    pub collision: Vec<f64>,
    pub radiative: Vec<f64>,
}

fn fluorescence(subshells: &[Subshell]) -> HashMap<u32, f64> {
    let mut out: HashMap<u32, f64> = HashMap::new();
    for s in subshells.iter().rev() {
        let r: f64 = s
            .transitions
            .iter()
            .map(|t| {
                let rj = out.get(&t.to).copied().unwrap_or(0.0);
                if t.second == 0 {
                    t.probability * (t.energy_ev + rj)
                } else {
                    t.probability * (rj + out.get(&t.second).copied().unwrap_or(0.0))
                }
            })
            .sum();
        out.insert(s.id, r);
    }
    out
}

#[derive(Clone, Debug)]
pub struct ShellLines {
    pub edge_kev: f64,
    pub energy_kev: Vec<f64>,
    pub probability: Vec<f64>,
}

#[derive(Clone, Debug)]
pub struct BremTable {
    t_kev: Vec<f64>,
    ln_t: Vec<f64>,
    u: Vec<Vec<f64>>,
    s: Vec<Vec<f64>>,
}

impl BremTable {
    fn parse(text: &str, path: &Path) -> Result<Self> {
        let mut t_kev = Vec::new();
        let mut u = Vec::new();
        let mut s = Vec::new();
        for line in text.lines().skip(1) {
            let v: Vec<f64> = line
                .split_whitespace()
                .filter_map(|x| x.parse().ok())
                .collect();
            if v.len() < 40 {
                continue;
            }
            let t_mev = v[0];
            if t_mev > 30.0 {
                break;
            }
            let last = if t_mev <= 5e-3 {
                0.99
            } else if t_mev <= 0.5 {
                1.0 - 50e-6 / t_mev
            } else {
                0.9999
            };
            let mut uu = vec![
                0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.975,
            ];
            uu.push(last);
            t_kev.push(t_mev * 1e3);
            u.push(uu);
            s.push((0..13).map(|j| v[1 + 3 * j]).collect());
        }
        if t_kev.len() < 2 {
            return Err(Error::format(path, "BremsLib SDCS table is empty"));
        }
        let ln_t = t_kev.iter().map(|&t| math::ln(t)).collect();
        Ok(Self { t_kev, ln_t, u, s })
    }

    fn row(&self, i: usize, u: f64) -> f64 {
        let g = &self.u[i];
        let u = u.clamp(0.0, g[g.len() - 1]);
        let j = (g.partition_point(|&v| v <= u).max(1) - 1).min(g.len() - 2);
        let t = (u - g[j]) / (g[j + 1] - g[j]);
        self.s[i][j] + t * (self.s[i][j + 1] - self.s[i][j])
    }

    pub fn scaled(&self, t_kev: f64, u: f64) -> f64 {
        let n = self.t_kev.len();
        if !((0.0..=1.0).contains(&u) && t_kev >= self.t_kev[0] && t_kev <= self.t_kev[n - 1]) {
            return 0.0;
        }
        let x = math::ln(t_kev);
        let i = (self.ln_t.partition_point(|&v| v <= x).max(1) - 1).min(n - 2);
        let w = (x - self.ln_t[i]) / (self.ln_t[i + 1] - self.ln_t[i]);
        self.row(i, u) + w * (self.row(i + 1, u) - self.row(i, u))
    }

    pub fn dsigma_dk(&self, z: u32, t_kev: f64, k_kev: f64) -> f64 {
        let zf = z as f64;
        zf * zf / k_kev * self.scaled(t_kev, k_kev / t_kev) * 1e-27
    }
}

pub struct OpenData {
    epdl: Endf,
    eadl: Endf,
    eedl: Option<Endf>,
    brems: Archive,
    pub air: Option<Material>,
    elements: Mutex<HashMap<u32, Arc<Element>>>,
    brem_tables: Mutex<HashMap<u32, Arc<BremTable>>>,
    angular_tables: Mutex<HashMap<u32, Arc<AngularTable>>>,
    muen_radiative: Mutex<HashMap<Vec<u64>, Vec<f64>>>,
}

impl std::fmt::Debug for OpenData {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("OpenData")
            .field("air", &self.air)
            .finish_non_exhaustive()
    }
}

impl OpenData {
    pub fn new(
        epdl: impl AsRef<Path>,
        eadl: impl AsRef<Path>,
        bremslib_zip: impl AsRef<Path>,
        air: Air,
    ) -> Result<Arc<Self>> {
        Self::build(epdl, eadl, None::<&Path>, bremslib_zip, air)
    }

    pub fn with_electrons(
        epdl: impl AsRef<Path>,
        eadl: impl AsRef<Path>,
        eedl: impl AsRef<Path>,
        bremslib_zip: impl AsRef<Path>,
        air: Air,
    ) -> Result<Arc<Self>> {
        Self::build(epdl, eadl, Some(eedl), bremslib_zip, air)
    }

    fn build(
        epdl: impl AsRef<Path>,
        eadl: impl AsRef<Path>,
        eedl: Option<impl AsRef<Path>>,
        bremslib_zip: impl AsRef<Path>,
        air: Air,
    ) -> Result<Arc<Self>> {
        let mut me = Self {
            epdl: Endf::open(epdl)?,
            eadl: Endf::open(eadl)?,
            eedl: eedl.map(Endf::open).transpose()?,
            brems: Archive::open(bremslib_zip)?,
            air: None,
            elements: Mutex::default(),
            brem_tables: Mutex::default(),
            angular_tables: Mutex::default(),
            muen_radiative: Mutex::default(),
        };
        me.air = match air {
            Air::SpekPyTable => None,
            Air::UsStandard1976 => Some(me.us_standard_air()?),
            Air::Conditions(c) => Some(me.air_at(&c)?),
            Air::Custom(m) => Some(m),
        };
        Ok(Arc::new(me))
    }

    pub fn us_standard_air(&self) -> Result<Material> {
        let mut atoms: Vec<(u32, f64)> = Vec::new();
        for &(formula, fraction) in US_STANDARD_1976_DRY_AIR {
            for &(z, n) in formula {
                match atoms.iter_mut().find(|(zz, _)| *zz == z) {
                    Some(a) => a.1 += n * fraction,
                    None => atoms.push((z, n * fraction)),
                }
            }
        }
        atoms.sort_by_key(|a| a.0);
        let mut mass = Vec::with_capacity(atoms.len());
        for &(z, n) in &atoms {
            mass.push((z, n * self.element(z)?.atomic_mass));
        }
        let total: f64 = mass.iter().map(|m| m.1).sum();
        Ok(Material {
            density: US_STANDARD_1976_SEA_LEVEL_DENSITY,
            elements: mass.into_iter().map(|(z, m)| (z, m / total)).collect(),
        })
    }

    pub fn air_at(&self, c: &AirConditions) -> Result<Material> {
        let t = c.temperature_c + KELVIN_OFFSET;
        let p = c.pressure_kpa * 1e3;
        if !(t > 0.0 && p > 0.0 && (0.0..=1.0).contains(&c.relative_humidity)) {
            return Err(Error::input(
                "air conditions need T above 0 K, p above 0 and relative humidity from 0 to 1",
            ));
        }
        let pv = if c.relative_humidity > 0.0 {
            c.relative_humidity * saturation_vapour_pressure_pa(t)?
        } else {
            0.0
        };
        if !(pv < p) {
            return Err(Error::input(
                "water vapour pressure exceeds the total pressure",
            ));
        }
        let mut dry: Vec<(u32, f64)> = Vec::new();
        for &(formula, fraction) in US_STANDARD_1976_DRY_AIR {
            for &(z, n) in formula {
                match dry.iter_mut().find(|(zz, _)| *zz == z) {
                    Some(a) => a.1 += n * fraction,
                    None => dry.push((z, n * fraction)),
                }
            }
        }
        let mut molar_dry = 0.0;
        for a in dry.iter_mut() {
            a.1 *= self.element(a.0)?.atomic_mass;
            molar_dry += a.1;
        }
        let (mh, mo) = (self.element(1)?.atomic_mass, self.element(8)?.atomic_mass);
        let molar_water = 2.0 * mh + mo;
        let scale = US_STANDARD_1976_SEA_LEVEL_DENSITY / US_STANDARD_1976_SEA_LEVEL_PRESSURE_PA
            * US_STANDARD_1976_SEA_LEVEL_TEMPERATURE_K
            / t;
        let rho_dry = scale * (p - pv);
        let rho_water = scale * pv * molar_water / molar_dry;
        let mut mass: Vec<(u32, f64)> = dry
            .into_iter()
            .map(|(z, m)| (z, rho_dry * m / molar_dry))
            .collect();
        for (z, m) in [(1, 2.0 * mh), (8, mo)] {
            let add = rho_water * m / molar_water;
            match mass.iter_mut().find(|(zz, _)| *zz == z) {
                Some(a) => a.1 += add,
                None => mass.push((z, add)),
            }
        }
        mass.sort_by_key(|a| a.0);
        let density = rho_dry + rho_water;
        Ok(Material {
            density,
            elements: mass.into_iter().map(|(z, m)| (z, m / density)).collect(),
        })
    }

    pub fn angular(&self, z: u32) -> Result<Arc<AngularTable>> {
        if let Some(t) = self
            .angular_tables
            .lock()
            .ok()
            .and_then(|m| m.get(&z).cloned())
        {
            return Ok(t);
        }
        let prefix = format!("BremsLib_v2.0/DDCS/DDCS_{z}_");
        let mut files: Vec<(f64, f64, String)> = Vec::new();
        for name in self.brems.names() {
            let Some(rest) = name.strip_prefix(&prefix) else {
                continue;
            };
            let Some(rest) = rest.strip_suffix(".txt") else {
                continue;
            };
            let mut parts = rest.split('_');
            let (Some(Ok(t)), Some(Ok(k)), None) = (
                parts.next().map(str::parse::<f64>),
                parts.next().map(str::parse::<f64>),
                parts.next(),
            ) else {
                continue;
            };
            if t > 0.0 && t <= DDCS_MAX_T_MEV {
                files.push((t, k / t, name.to_string()));
            }
        }
        files.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        let mut ln_t = Vec::new();
        let mut u: Vec<Vec<f64>> = Vec::new();
        let mut pdf: Vec<Vec<Vec<f64>>> = Vec::new();
        let mut last_t = f64::NAN;
        for (t, uu, name) in files {
            if t != last_t {
                ln_t.push(math::ln(t * 1e3));
                u.push(Vec::new());
                pdf.push(Vec::new());
                last_t = t;
            }
            let bytes = self.brems.read(&name)?;
            let text = String::from_utf8_lossy(&bytes);
            let row = AngularTable::parse_pdf(&text, self.brems.path(), &name)?;
            u.last_mut().expect("row").push(uu);
            pdf.last_mut().expect("row").push(row);
        }
        if ln_t.is_empty() || u.iter().any(|g| g.len() < 2) {
            return Err(Error::format(
                self.brems.path(),
                &format!("BremsLib has no angular distributions for Z = {z}"),
            ));
        }
        let t = Arc::new(AngularTable { ln_t, u, pdf });
        if let Ok(mut m) = self.angular_tables.lock() {
            m.insert(z, t.clone());
        }
        Ok(t)
    }

    pub fn element(&self, z: u32) -> Result<Arc<Element>> {
        if let Some(e) = self.elements.lock().ok().and_then(|m| m.get(&z).cloned()) {
            return Ok(e);
        }
        let need = |mt: u32| -> Result<Tab1> {
            self.epdl
                .tab(z, 23, mt)?
                .ok_or_else(|| Error::input(format!("EPDL has no MT {mt} for Z = {z}")))
        };
        let total = need(501)?;
        let coherent = need(502)?;
        let incoherent = need(504)?;
        let s_fn = self
            .epdl
            .tab(z, 27, 504)?
            .ok_or_else(|| Error::input(format!("EPDL has no scattering function for Z = {z}")))?;
        let mut photo_shells = Vec::new();
        for mt in 534..=572 {
            if let Some(t) = self.epdl.tab(z, 23, mt)? {
                photo_shells.push((mt - 533, t));
            }
        }
        let subshells = self.eadl.subshells(z)?;
        let fluorescence_ev = fluorescence(&subshells);
        let (lo, hi) = (math::ln(1e3), math::ln(1e6));
        let inc_ln_e: Vec<f64> = (0..INC_GRID)
            .map(|i| lo + (hi - lo) * i as f64 / (INC_GRID - 1) as f64)
            .collect();
        let inc_transfer = inc_ln_e
            .iter()
            .map(|&x| {
                let (tot, tr) = incoherent_integrals(math::exp(x), &s_fn);
                if tot > 0.0 {
                    tr / tot
                } else {
                    0.0
                }
            })
            .collect();
        let el = Arc::new(Element {
            z,
            atomic_mass: self.epdl.awr(z)? * NEUTRON_MASS_U,
            total,
            coherent,
            incoherent,
            photo_shells,
            fluorescence_ev,
            inc_ln_e,
            inc_transfer,
            s_fn,
            subshells,
        });
        if let Ok(mut m) = self.elements.lock() {
            m.insert(z, el.clone());
        }
        Ok(el)
    }

    pub fn scattering_function(&self, z: u32) -> Result<Tab1> {
        self.epdl
            .tab(z, 27, 504)?
            .ok_or_else(|| Error::input(format!("EPDL has no scattering function for Z = {z}")))
    }

    pub fn mu_composition(&self, m: &Material, k: &[f64]) -> Result<Vec<f64>> {
        let mut total = vec![0.0; k.len()];
        for &(z, w) in &m.elements {
            let el = self.element(z)?;
            for (t, &kk) in total.iter_mut().zip(k) {
                *t += w * el.mu_over_rho(kk, true);
            }
        }
        Ok(total.into_iter().map(|x| x * m.density).collect())
    }

    pub fn muen_composition(&self, m: &Material, k: &[f64]) -> Result<Vec<f64>> {
        let mut total = vec![0.0; k.len()];
        for &(z, w) in &m.elements {
            let el = self.element(z)?;
            for (t, &kk) in total.iter_mut().zip(k) {
                *t += w * el.muen_over_rho(kk);
            }
        }
        Ok(total)
    }

    pub fn has_electrons(&self) -> bool {
        self.eedl.is_some()
    }

    pub fn stopping_power(&self, z: u32, t_ev: &[f64]) -> Result<StoppingPower> {
        let eedl = self.eedl.as_ref().ok_or_else(|| {
            Error::input("electron data (EEDL) is required: use OpenData::with_electrons")
        })?;
        let need = |mf: u32, mt: u32| -> Result<Tab1> {
            eedl.tab(z, mf, mt)?
                .ok_or_else(|| Error::input(format!("EEDL has no MF {mf} MT {mt} for Z = {z}")))
        };
        let lost = |mt: u32| -> Result<Tab1> {
            eedl.energy_loss(z, mt)?.ok_or_else(|| {
                Error::input(format!("EEDL has no energy loss for MT {mt}, Z = {z}"))
            })
        };
        let (brem, brem_loss) = (need(23, 527)?, lost(527)?);
        let (exc, exc_loss) = (need(23, 528)?, lost(528)?);
        let el = self.element(z)?;
        let mut shells = Vec::new();
        for mt in 534..=572 {
            let (Some(sigma), Some((e, m))) = (eedl.tab(z, 23, mt)?, eedl.mean_secondary(z, mt)?)
            else {
                continue;
            };
            let b = el
                .subshells
                .iter()
                .find(|s| s.id == mt - 533)
                .map_or(0.0, |s| s.binding_ev);
            shells.push((sigma, e, m, b));
        }
        let scale = el.per_gram();
        let mut collision = Vec::with_capacity(t_ev.len());
        let mut radiative = Vec::with_capacity(t_ev.len());
        for &t in t_ev {
            let mut col = exc.eval(t) * exc_loss.eval(t);
            for (sigma, e, m, b) in &shells {
                let mean = numeric::np_interp(t, e, m);
                col += sigma.eval(t) * (b + mean);
            }
            collision.push(col * scale);
            radiative.push(brem.eval(t) * brem_loss.eval(t) * scale);
        }
        Ok(StoppingPower {
            t_ev: t_ev.to_vec(),
            collision,
            radiative,
        })
    }

    pub fn radiative_yield(&self, m: &Material) -> Result<RadiativeYield> {
        let (lo, hi) = (math::ln(YIELD_LO_EV), math::ln(YIELD_HI_EV));
        let ln_t: Vec<f64> = (0..YIELD_GRID)
            .map(|i| lo + (hi - lo) * i as f64 / (YIELD_GRID - 1) as f64)
            .collect();
        let t: Vec<f64> = ln_t.iter().map(|&x| math::exp(x)).collect();
        let mut col = vec![0.0; t.len()];
        let mut rad = vec![0.0; t.len()];
        for &(z, w) in &m.elements {
            let sp = self.stopping_power(z, &t)?;
            for i in 0..t.len() {
                col[i] += w * sp.collision[i];
                rad[i] += w * sp.radiative[i];
            }
        }
        let ratio: Vec<f64> = (0..t.len())
            .map(|i| {
                let s = col[i] + rad[i];
                if s > 0.0 {
                    rad[i] / s
                } else {
                    0.0
                }
            })
            .collect();
        let mut integral = 0.0;
        let mut y = Vec::with_capacity(t.len());
        y.push(0.0);
        for i in 1..t.len() {
            integral += 0.5 * (ratio[i - 1] + ratio[i]) * (t[i] - t[i - 1]);
            y.push(integral / t[i]);
        }
        Ok(RadiativeYield { ln_t, y })
    }

    pub fn muen_composition_radiative(&self, m: &Material, k: &[f64]) -> Result<Vec<f64>> {
        let key: Vec<u64> = std::iter::once(m.density.to_bits())
            .chain(
                m.elements
                    .iter()
                    .flat_map(|&(z, w)| [z as u64, w.to_bits()]),
            )
            .chain(std::iter::once(u64::MAX))
            .chain(k.iter().map(|v| v.to_bits()))
            .collect();
        if let Some(v) = self
            .muen_radiative
            .lock()
            .ok()
            .and_then(|c| c.get(&key).cloned())
        {
            return Ok(v);
        }
        let y = self.radiative_yield(m)?;
        let mut total = vec![0.0; k.len()];
        for &(z, w) in &m.elements {
            let el = self.element(z)?;
            for (t, &kk) in total.iter_mut().zip(k) {
                *t += w * el.muen_over_rho_radiative(kk, &y);
            }
        }
        if let Ok(mut c) = self.muen_radiative.lock() {
            c.insert(key, total.clone());
        }
        Ok(total)
    }

    pub fn material_from_formula(&self, formula: &str, density: f64) -> Result<Material> {
        Material::from_formula(formula, density, |z| Ok(self.element(z)?.atomic_mass))
    }

    pub fn water(&self) -> Result<Material> {
        let (h, o) = (self.element(1)?.atomic_mass, self.element(8)?.atomic_mass);
        let total = 2.0 * h + o;
        Ok(Material {
            density: 1.0,
            elements: vec![(1, 2.0 * h / total), (8, o / total)],
        })
    }

    pub fn shell_lines(&self, z: u32, designator: u32) -> Result<Option<ShellLines>> {
        let el = self.element(z)?;
        let Some(s) = el.subshells.iter().find(|s| s.id == designator) else {
            return Ok(None);
        };
        let rad: Vec<_> = s.transitions.iter().filter(|t| t.second == 0).collect();
        let sum: f64 = rad.iter().map(|t| t.probability).sum();
        Ok(Some(ShellLines {
            edge_kev: s.binding_ev / 1e3,
            energy_kev: rad.iter().map(|t| t.energy_ev / 1e3).collect(),
            probability: rad.iter().map(|t| t.probability / sum).collect(),
        }))
    }

    pub fn brem(&self, z: u32) -> Result<Arc<BremTable>> {
        if let Some(t) = self
            .brem_tables
            .lock()
            .ok()
            .and_then(|m| m.get(&z).cloned())
        {
            return Ok(t);
        }
        let name = format!("BremsLib_v2.0/SDCS/SDCS_{z}.txt");
        let bytes = self.brems.read(&name)?;
        let text = String::from_utf8_lossy(&bytes);
        let t = Arc::new(BremTable::parse(&text, self.brems.path())?);
        if let Ok(mut m) = self.brem_tables.lock() {
            m.insert(z, t.clone());
        }
        Ok(t)
    }
}
