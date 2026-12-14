use crate::endf::{Endf, Subshell, Tab1};
use crate::error::{Error, Result};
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
    SpekPyTable,
    Custom(Material),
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
        let x = (k_kev * 1e3).ln();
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
    let x = e_ev / HC_EV_ANGSTROM * ((1.0 - mu) / 2.0).max(0.0).sqrt();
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
        let ln_t = t_kev.iter().map(|t: &f64| t.ln()).collect();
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
        let x = t_kev.ln();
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
    brems: Archive,
    pub air: Option<Material>,
    elements: Mutex<HashMap<u32, Arc<Element>>>,
    brem_tables: Mutex<HashMap<u32, Arc<BremTable>>>,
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
        let mut me = Self {
            epdl: Endf::open(epdl)?,
            eadl: Endf::open(eadl)?,
            brems: Archive::open(bremslib_zip)?,
            air: None,
            elements: Mutex::default(),
            brem_tables: Mutex::default(),
        };
        me.air = match air {
            Air::SpekPyTable => None,
            Air::UsStandard1976 => Some(me.us_standard_air()?),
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
        let (lo, hi) = ((1e3f64).ln(), (1e6f64).ln());
        let inc_ln_e: Vec<f64> = (0..INC_GRID)
            .map(|i| lo + (hi - lo) * i as f64 / (INC_GRID - 1) as f64)
            .collect();
        let inc_transfer = inc_ln_e
            .iter()
            .map(|&x| {
                let (tot, tr) = incoherent_integrals(x.exp(), &s_fn);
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
