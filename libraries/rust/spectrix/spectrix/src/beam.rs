use crate::aniso::{self, Angular, BremSource, Emission, Shape, Surface, Target};
use crate::error::{Error, Result};
use crate::math::{self, PI};
use crate::numeric;
use crate::open::OpenData;
use crate::tables::{DataDir, Material, Medium, MuSource, MuTable, Preset};
use std::collections::HashMap;
use std::sync::Arc;

const ELECTRONS_PER_MAS: f64 = 1.0e-3 / 1.602e-19;
const KEV_TO_UGY: f64 = 1.6022e-16 * 1.0e6;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Physics {
    Casim,
    Kqp,
    Sim,
    Uni,
    Diff,
    Classical,
    SpekpyV1,
    SpekCalc,
}

impl Physics {
    pub fn parse(s: &str) -> Result<Self> {
        Ok(match s.to_ascii_lowercase().as_str() {
            "casim" | "spekpy-v2-casim" => Physics::Casim,
            "kqp" | "spekpy-v2-kqp" => Physics::Kqp,
            "sim" | "spekpy-v2-sim" => Physics::Sim,
            "uni" | "spekpy-v2-uni" => Physics::Uni,
            "diff" | "spekpy-v2-diff" => Physics::Diff,
            "classical" | "spekpy-v2-classical" => Physics::Classical,
            "default" | "spekpy-v1" => Physics::SpekpyV1,
            "legacy" | "spekcalc" => Physics::SpekCalc,
            _ => return Err(Error::input(format!("physics '{s}'"))),
        })
    }

    pub fn name(self) -> &'static str {
        match self {
            Physics::Casim => "spekpy-v2-casim",
            Physics::Kqp => "spekpy-v2-kqp",
            Physics::Sim => "spekpy-v2-sim",
            Physics::Uni => "spekpy-v2-uni",
            Physics::Diff => "spekpy-v2-diff",
            Physics::Classical => "spekpy-v2-classical",
            Physics::SpekpyV1 => "spekpy-v1",
            Physics::SpekCalc => "spekcalc",
        }
    }

    fn is_v1(self) -> bool {
        matches!(self, Physics::SpekpyV1 | Physics::SpekCalc)
    }

    fn model(self) -> (Shape, bool, BremSource) {
        match self {
            Physics::Kqp => (Shape::Kqp, false, BremSource::Nist),
            Physics::Sim => (Shape::Sim, false, BremSource::Nist),
            Physics::Uni => (Shape::Uni, false, BremSource::Nist),
            Physics::Diff => (Shape::Uni, true, BremSource::Nist),
            Physics::Classical => (Shape::Uni, false, BremSource::Classical),
            _ => (Shape::Casim, false, BremSource::Nist),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Params {
    pub kvp: Option<f64>,
    pub th: Option<f64>,
    pub dk: f64,
    pub physics: Option<Physics>,
    pub mu_data_source: Option<MuSource>,
    pub targ: Target,
    pub shift: Option<f64>,
    pub thick: Option<f64>,
    pub trans: bool,
    pub brem_source: Option<BremSource>,
    pub tables: Tables,
    pub open: Option<Arc<OpenData>>,
    pub geometry: Geometry,
    pub refine: Refinements,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Refinements {
    pub angular: Angular,
    pub anode_roughness_um: f64,
    pub radiative_loss: bool,
}

impl Refinements {
    pub fn extended() -> Self {
        Self {
            angular: Angular::PartialWave,
            anode_roughness_um: 0.0,
            radiative_loss: true,
        }
    }

    pub fn is_spekpy(&self) -> bool {
        *self == Self::default()
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Tables {
    #[default]
    Open,
    SpekPy,
}

impl Tables {
    pub fn name(self) -> &'static str {
        match self {
            Tables::Open => "open",
            Tables::SpekPy => "spekpy",
        }
    }

    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "open" => Ok(Tables::Open),
            "spekpy" => Ok(Tables::SpekPy),
            _ => Err(Error::input(format!(
                "tables '{s}' (expected 'open' or 'spekpy')"
            ))),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Geometry {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub mas: f64,
    pub brem: bool,
    pub char: bool,
    pub obli: bool,
}

impl Default for Geometry {
    fn default() -> Self {
        Self {
            x: 0.0,
            y: 0.0,
            z: 100.0,
            mas: 1.0,
            brem: true,
            char: true,
            obli: true,
        }
    }
}

impl Default for Params {
    fn default() -> Self {
        Self {
            kvp: None,
            th: None,
            dk: 0.5,
            physics: None,
            mu_data_source: None,
            targ: Target::W,
            shift: None,
            thick: None,
            trans: false,
            brem_source: None,
            tables: Tables::Open,
            open: None,
            geometry: Geometry::default(),
            refine: Refinements::default(),
        }
    }
}

#[derive(Clone, Debug, Default)]
pub(crate) struct Filtration {
    pub(crate) filters: Vec<(String, f64)>,
    pub(crate) mut_fil: Vec<Vec<f64>>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kerma {
    Air,
    Water,
}

#[derive(Clone, Debug)]
pub struct StandardResults {
    pub k: Vec<f64>,
    pub spk: Vec<f64>,
    pub kerma: f64,
    pub flu: f64,
    pub emean: f64,
    pub hvl_1_al: f64,
    pub hvl_2_al: f64,
    pub hc_al: f64,
    pub eeff_al: f64,
    pub hvl_1_cu: f64,
    pub hvl_2_cu: f64,
    pub hc_cu: f64,
    pub eeff_cu: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct SpectrumOptions {
    pub edges: bool,
    pub flu: bool,
    pub diff: bool,
    pub sig: Option<f64>,
    pub addend: bool,
}

impl Default for SpectrumOptions {
    fn default() -> Self {
        Self {
            edges: false,
            flu: true,
            diff: true,
            sig: None,
            addend: false,
        }
    }
}

pub(crate) enum Attenuation {
    Table(Arc<MuTable>),
    Open(Arc<OpenData>),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Reference {
    Kerma(f64),
    Flu(f64),
}

#[derive(Clone, Debug)]
pub(crate) struct External {
    pub(crate) path: String,
    pub(crate) delimiter: Option<char>,
}

pub struct Beam {
    pub(crate) data: DataDir,
    pub(crate) params: Params,
    pub(crate) kvp: f64,
    pub(crate) th: f64,
    pub(crate) dk: f64,
    pub(crate) physics: Physics,
    pub(crate) brem_source: BremSource,
    pub(crate) trans: bool,
    pub(crate) geometry: Geometry,
    pub(crate) k: Vec<f64>,
    pub(crate) emission: Emission,
    pub(crate) surface: Surface,
    pub(crate) mu: Attenuation,
    pub(crate) muen_air: Vec<f64>,
    pub(crate) muen_water: Vec<f64>,
    pub(crate) base: Vec<f64>,
    pub(crate) materials: HashMap<String, Material>,
    pub(crate) mu_cache: HashMap<String, Vec<f64>>,
    pub(crate) filtration: Filtration,
    pub(crate) norm: Option<f64>,
    pub(crate) reference: Option<Reference>,
    pub(crate) external: Option<External>,
}

impl Beam {
    pub fn new(data: DataDir, p: Params) -> Result<Self> {
        let targ = p.targ;
        let kvp = p
            .kvp
            .unwrap_or(if targ == Target::W { 100.0 } else { 30.0 });
        let physics = match p.physics {
            Some(ph) => ph,
            None if p.trans => Physics::Kqp,
            None => Physics::Casim,
        };
        if physics.is_v1() {
            return Err(Error::Unsupported(
                "SpekPy v1 and SpekCalc physics models are not ported".into(),
            ));
        }
        let (lo, hi) = targ.kvp_range();
        if !(kvp >= lo && kvp <= hi) {
            return Err(Error::input(format!(
                "kvp {kvp} outside {lo} to {hi} kV for the selected target"
            )));
        }
        if let Some(s) = p.shift {
            if !(-0.5..=0.5).contains(&s) {
                return Err(Error::input("shift outside -0.5 to +0.5"));
            }
        }
        let th = if p.trans {
            if p.thick.is_none() {
                return Err(Error::input(
                    "target thickness must be specified for a transmission target",
                ));
            }
            let th = p.th.unwrap_or(-90.0);
            if th > 0.0 {
                return Err(Error::input(
                    "angle 'th' must be less than zero for a transmission target",
                ));
            }
            th
        } else {
            p.th.unwrap_or(12.0)
        };
        if !(p.dk > 0.0) {
            return Err(Error::input("dk must be positive"));
        }
        let g = p.geometry;
        if !(g.z.is_finite() && g.z != 0.0 && g.x.is_finite() && g.y.is_finite()) {
            return Err(Error::input("x, y and z must be finite with z non-zero"));
        }
        let r = p.refine;
        if !(r.anode_roughness_um.is_finite() && r.anode_roughness_um >= 0.0) {
            return Err(Error::input("anode roughness must be zero or positive"));
        }
        let open = resolve_open(&p)?;
        if r.radiative_loss && !open.as_ref().is_some_and(|o| o.has_electrons()) {
            return Err(Error::input(
                "radiative_loss needs electron data: build OpenData with OpenData::with_electrons",
            ));
        }
        if open.is_none() && !r.is_spekpy() {
            return Err(Error::input(
                "refinements need open data: set Params::tables = Tables::Open and Params::open",
            ));
        }
        let dk = p.dk;
        let shift = p.shift.unwrap_or(0.0);
        let eps = 1e-6;
        let n = (((kvp - dk + shift * dk) - 1.0 + eps) / dk).trunc() as i64 + 1;
        if n < 2 {
            return Err(Error::input("kvp too low for the requested bin width"));
        }
        let n = n as usize;
        let (k, _) = numeric::linspace(kvp - dk * (n as f64 - 0.5), kvp - dk * 0.5, n);
        let k: Vec<f64> = k.into_iter().map(|v| v + shift * dk).collect();
        let (shape, diffuse, brsrc) = physics.model();
        let input = aniso::Input {
            target: targ,
            shape,
            diffuse,
            brsrc: p.brem_source.unwrap_or(match (&open, brsrc) {
                (Some(_), BremSource::Nist) => BremSource::BremsLib,
                _ => brsrc,
            }),
            x: g.x,
            y: g.y,
            z: g.z,
            k: &k,
            th,
            kvp,
            thick_um: p.thick,
            trans: p.trans,
            open: open.as_deref(),
            angular: r.angular,
        };
        let brem_source = input.brsrc;
        let (emission, surface) = aniso::emission(&data, &input)?;
        Beam::assemble(
            data,
            p,
            open,
            kvp,
            th,
            physics,
            brem_source,
            k,
            emission,
            surface,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn assemble(
        data: DataDir,
        p: Params,
        open: Option<Arc<OpenData>>,
        kvp: f64,
        th: f64,
        physics: Physics,
        brem_source: BremSource,
        k: Vec<f64>,
        emission: Emission,
        surface: Surface,
    ) -> Result<Self> {
        let g = p.geometry;
        let source = p.mu_data_source.unwrap_or(MuSource::Pene);
        let bet = math::atan(g.y / g.z);
        let alpp = PI / 2.0 - th * PI / 180.0 - math::atan(g.x / g.z);
        let surface_cm = p.refine.anode_roughness_um * 1e-4;
        let base = emitted(&emission, &surface, surface_cm, k.len(), &g, alpp, bet);
        let rad = p.refine.radiative_loss;
        Ok(Self {
            mu: match &open {
                Some(o) => Attenuation::Open(o.clone()),
                None => Attenuation::Table(data.mu(source)?),
            },
            muen_air: match open.as_ref().and_then(|o| o.air.clone().map(|a| (o, a))) {
                Some((o, air)) if rad => o.muen_composition_radiative(&air, &k)?,
                Some((o, air)) => o.muen_composition(&air, &k)?,
                None => data.muen(source, Medium::Air)?.eval(&k),
            },
            muen_water: match &open {
                Some(o) if rad => o.muen_composition_radiative(&o.water()?, &k)?,
                Some(o) => o.muen_composition(&o.water()?, &k)?,
                None => data.muen(source, Medium::Water)?.eval(&k),
            },
            base,
            data,
            kvp,
            th,
            dk: p.dk,
            physics,
            brem_source,
            trans: p.trans,
            geometry: g,
            params: Params {
                kvp: Some(kvp),
                th: Some(th),
                physics: Some(physics),
                brem_source: Some(brem_source),
                ..p
            },
            k,
            emission,
            surface,
            materials: HashMap::new(),
            mu_cache: HashMap::new(),
            filtration: Filtration::default(),
            norm: None,
            reference: None,
            external: None,
        })
    }

    pub fn from_preset(data: DataDir, name: &str, base: Params) -> Result<(Self, Preset)> {
        let pr = data.preset(name)?;
        let air = match base.tables {
            Tables::Open => base.open.as_ref().and_then(|o| o.air.clone()),
            Tables::SpekPy => None,
        };
        let params = Params {
            kvp: Some(pr.kvp),
            th: Some(pr.th),
            dk: pr.dk,
            geometry: Geometry {
                x: pr.x,
                y: pr.y,
                z: pr.z,
                mas: pr.mas,
                brem: pr.brem,
                char: pr.char,
                obli: pr.obli,
            },
            ..base
        };
        let mut s = Beam::new(data, params)?;
        for (filter, t) in &pr.filters {
            if let (true, Some(a)) = (filter.starts_with("Air"), &air) {
                s.add_material(filter, a.clone());
            }
            s.filter(filter, *t)?;
        }
        Ok((s, pr))
    }

    pub fn set_anode_roughness(&mut self, um: f64) -> Result<&mut Self> {
        if !(um.is_finite() && um >= 0.0) {
            return Err(Error::input("anode roughness must be zero or positive"));
        }
        if um > 0.0 && (self.external.is_some() || self.surface.mu_brem.is_empty()) {
            return Err(Error::Unsupported(
                "anode roughness needs a modelled beam, not an imported spectrum".into(),
            ));
        }
        self.params.refine.anode_roughness_um = um;
        let g = self.geometry;
        let bet = math::atan(g.y / g.z);
        let alpp = PI / 2.0 - self.th * PI / 180.0 - math::atan(g.x / g.z);
        self.base = emitted(
            &self.emission,
            &self.surface,
            um * 1e-4,
            self.k.len(),
            &g,
            alpp,
            bet,
        );
        match self.reference {
            Some(Reference::Kerma(v)) => {
                self.set_ref_kerma(Some(v));
            }
            Some(Reference::Flu(v)) => {
                self.set_ref_flu(Some(v));
            }
            None => {}
        }
        Ok(self)
    }

    pub fn kvp(&self) -> f64 {
        self.kvp
    }

    pub fn th(&self) -> f64 {
        self.th
    }

    pub fn physics(&self) -> Physics {
        self.physics
    }

    pub fn k(&self) -> &[f64] {
        &self.k
    }

    pub fn filters(&self) -> &[(String, f64)] {
        &self.filtration.filters
    }

    pub fn add_material(&mut self, name: &str, m: Material) {
        self.mu_cache.remove(name);
        self.materials.insert(name.to_string(), m);
    }

    fn mu_composition(&mut self, name: &str) -> Result<Vec<f64>> {
        if let Some(v) = self.mu_cache.get(name) {
            return Ok(v.clone());
        }
        let m = match self.materials.get(name) {
            Some(m) => m.clone(),
            None => self.data.material(name)?,
        };
        let v = match &self.mu {
            Attenuation::Table(t) => t.mu_composition(&m, &self.k)?,
            Attenuation::Open(o) => o.mu_composition(&m, &self.k)?,
        };
        self.mu_cache.insert(name.to_string(), v.clone());
        Ok(v)
    }

    fn mu_t(&mut self, name: &str, t: f64) -> Result<Vec<f64>> {
        Ok(self
            .mu_composition(name)?
            .into_iter()
            .map(|m| m * t * 0.1)
            .collect())
    }

    fn with_filter(&mut self, mut f: Filtration, name: &str, t: f64) -> Result<Filtration> {
        match f.filters.iter().position(|(n, _)| n == name) {
            Some(i) => {
                let total = f.filters[i].1 + t;
                f.filters.remove(i);
                f.mut_fil.remove(i);
                f.mut_fil.push(self.mu_t(name, total)?);
                f.filters.push((name.to_string(), total));
            }
            None => {
                f.mut_fil.push(self.mu_t(name, t)?);
                f.filters.push((name.to_string(), t));
            }
        }
        Ok(f)
    }

    pub fn filter(&mut self, name: &str, t: f64) -> Result<&mut Self> {
        let f = std::mem::take(&mut self.filtration);
        self.filtration = self.with_filter(f, name, t)?;
        Ok(self)
    }

    pub fn multi_filter(&mut self, list: &[(String, f64)]) -> Result<&mut Self> {
        for (name, t) in list {
            self.filter(name, *t)?;
        }
        Ok(self)
    }

    pub fn clear_filters(&mut self) -> &mut Self {
        self.filtration = Filtration::default();
        self
    }

    pub fn set_ref_kerma(&mut self, ref_kerma: Option<f64>) -> &mut Self {
        self.norm = None;
        self.reference = ref_kerma.map(Reference::Kerma);
        if let Some(r) = ref_kerma {
            let kerma = self.kerma_with(&self.filtration, &self.geometry, Kerma::Air, false);
            self.norm = Some(r / kerma);
        }
        self
    }

    pub fn set_ref_flu(&mut self, ref_flu: Option<f64>) -> &mut Self {
        self.norm = None;
        self.reference = ref_flu.map(Reference::Flu);
        if let Some(r) = ref_flu {
            let flu = self.flu_with(&self.filtration, &self.geometry);
            self.norm = Some(r / flu);
        }
        self
    }

    fn spk_with(&self, f: &Filtration, g: &Geometry) -> Vec<f64> {
        let nk = self.k.len();
        let dscale = 1.0 / (math::pow(g.x, 2.0) + math::pow(g.y, 2.0) + math::pow(g.z, 2.0));
        let norm = self.norm.unwrap_or(1.0);
        let bet = math::atan(g.y / g.z);
        let alp = math::atan(g.x / g.z);
        let alpp = PI / 2.0 - self.th * PI / 180.0 - alp;
        let visible = ((!self.trans && !(alpp.abs() > PI / 2.0))
            || (self.trans && !(alpp.abs() < PI / 2.0)))
            && !(bet.abs() > PI / 2.0);
        if !visible {
            return vec![0.0; nk];
        }
        let fo = if g.obli {
            math::sqrt(1.0 + math::pow(math::tan(alp), 2.0) + math::pow(math::tan(bet), 2.0))
        } else {
            1.0
        };
        let fext: Vec<f64> = if f.mut_fil.is_empty() {
            vec![1.0; nk]
        } else {
            let mut tot = f.mut_fil[0].clone();
            for m in &f.mut_fil[1..] {
                tot.iter_mut().zip(m).for_each(|(a, b)| *a += b);
            }
            tot.iter().map(|&v| math::exp(-v * fo)).collect()
        };
        let scale = norm * ELECTRONS_PER_MAS * g.mas * dscale;
        let fresh;
        let base: &[f64] = if g == &self.geometry {
            &self.base
        } else {
            fresh = emitted(
                &self.emission,
                &self.surface,
                self.params.refine.anode_roughness_um * 1e-4,
                nk,
                g,
                alpp,
                bet,
            );
            &fresh
        };
        (0..nk).map(|i| scale * fext[i] * base[i]).collect()
    }

    fn kerma_with(&self, f: &Filtration, g: &Geometry, to: Kerma, per_mas: bool) -> f64 {
        let spk = self.spk_with(f, g);
        let muen = match to {
            Kerma::Air => &self.muen_air,
            Kerma::Water => &self.muen_water,
        };
        let mas_ = if per_mas {
            1.0 / self.geometry.mas
        } else {
            1.0
        };
        let dk = self.k[1] - self.k[0];
        let terms: Vec<f64> = (0..self.k.len())
            .map(|i| self.k[i] * spk[i] * mas_ * (1.0e3 * muen[i]))
            .collect();
        KEV_TO_UGY * numeric::sum(&terms) * dk
    }

    fn flu_with(&self, f: &Filtration, g: &Geometry) -> f64 {
        numeric::sum(&self.spk_with(f, g)) * self.dk
    }

    fn emean_with(&self, f: &Filtration, g: &Geometry) -> f64 {
        let spk = self.spk_with(f, g);
        let ek: Vec<f64> = spk.iter().zip(&self.k).map(|(s, k)| s * k).collect();
        numeric::sum(&ek) / numeric::sum(&spk)
    }

    fn thickness_for_fraction(
        &mut self,
        g: &Geometry,
        matl: &str,
        frac: f64,
        to: Kerma,
    ) -> Result<f64> {
        self.mu_composition(matl)?;
        let base = self.filtration.clone();
        let d0 = self.kerma_with(&base, g, to, false);
        let mut err = None;
        let t = numeric::brent(|t| {
            let f = match self.with_filter(base.clone(), matl, t) {
                Ok(f) => f,
                Err(e) => {
                    err = Some(e);
                    return f64::INFINITY;
                }
            };
            let d = self.kerma_with(&f, g, to, false);
            if d.is_infinite() || d0.is_infinite() {
                f64::INFINITY
            } else {
                math::pow(frac - d / d0, 2.0)
            }
        });
        match err {
            Some(e) => Err(e),
            None => Ok(t),
        }
    }

    fn eeff_with(&mut self, g: &Geometry, matl: &str, to: Kerma) -> Result<f64> {
        let hvl = self.thickness_for_fraction(g, matl, 0.5, to)?;
        let mu_target = 10.0 * math::ln(2.0) / hvl;
        let mu = self.mu_composition(matl)?;
        let ln_k: Vec<f64> = self.k.iter().map(|&v| math::ln(v)).collect();
        let ln_mu: Vec<f64> = mu.iter().map(|&v| math::ln(v)).collect();
        Ok(numeric::bounded(
            |e| {
                math::pow(
                    mu_target - math::exp(numeric::interp_bounded(math::ln(e), &ln_k, &ln_mu)),
                    2.0,
                )
            },
            1.0,
            self.kvp,
        ))
    }

    pub fn spk(&self) -> Vec<f64> {
        self.spk_with(&self.filtration, &self.geometry)
    }

    pub fn spk_at(&self, g: &Geometry) -> Vec<f64> {
        self.spk_with(&self.filtration, g)
    }

    pub fn spectrum(&self, o: &SpectrumOptions) -> (Vec<f64>, Vec<f64>) {
        self.spectrum_at(&self.geometry, o)
    }

    pub fn spectrum_at(&self, g: &Geometry, o: &SpectrumOptions) -> (Vec<f64>, Vec<f64>) {
        let k = &self.k;
        let mut spk = self.spk_with(&self.filtration, g);
        if let Some(sig) = o.sig {
            spk = gaussian_filter(&spk, sig / self.dk);
        }
        let spk: Vec<f64> = match (o.flu, o.diff) {
            (true, true) => spk,
            (false, true) => spk.iter().zip(k).map(|(s, k)| s * k).collect(),
            (true, false) => spk.iter().map(|s| s * self.dk).collect(),
            (false, false) => spk.iter().zip(k).map(|(s, k)| s * k * self.dk).collect(),
        };
        output_arrays(k, &spk, o.edges, o.addend)
    }

    pub fn kerma(&self, per_mas: bool, to: Kerma) -> f64 {
        self.kerma_with(&self.filtration, &self.geometry, to, per_mas)
    }

    pub fn flu(&self) -> f64 {
        self.flu_with(&self.filtration, &self.geometry)
    }

    pub fn eflu(&self) -> f64 {
        self.flu() * self.emean()
    }

    pub fn norm_flu(&self, kerma: f64) -> f64 {
        self.flu() * kerma / self.kerma(false, Kerma::Air)
    }

    pub fn emean(&self) -> f64 {
        self.emean_with(&self.filtration, &self.geometry)
    }

    pub fn hvl1(&mut self, matl: &str, to: Kerma) -> Result<f64> {
        let g = self.geometry;
        self.thickness_for_fraction(&g, matl, 0.5, to)
    }

    pub fn hvl2(&mut self, matl: &str, to: Kerma) -> Result<f64> {
        let g = self.geometry;
        let h1 = self.thickness_for_fraction(&g, matl, 0.5, to)?;
        Ok(self.thickness_for_fraction(&g, matl, 0.25, to)? - h1)
    }

    pub fn hc(&mut self, matl: &str, to: Kerma) -> Result<f64> {
        let h1 = self.hvl1(matl, to)?;
        let h2 = self.hvl2(matl, to)?;
        Ok(h1 / h2)
    }

    pub fn eeff(&mut self, matl: &str, to: Kerma) -> Result<f64> {
        let g = self.geometry;
        self.eeff_with(&g, matl, to)
    }

    pub fn matl_for_fraction(&mut self, matl: &str, frac: f64, to: Kerma) -> Result<f64> {
        let g = self.geometry;
        self.thickness_for_fraction(&g, matl, frac, to)
    }

    pub fn matl_for_hvl(&mut self, matl: &str, hvl_matl: &str, hvl: f64, to: Kerma) -> Result<f64> {
        let g = self.geometry;
        self.mu_composition(matl)?;
        self.mu_composition(hvl_matl)?;
        let base = self.filtration.clone();
        let mut err = None;
        let t = numeric::brent(|t| {
            let r = self.with_filter(base.clone(), matl, t).and_then(|f0| {
                Ok((
                    self.kerma_with(&f0, &g, to, false),
                    self.with_filter(f0, hvl_matl, hvl)?,
                ))
            });
            let (d0, f1) = match r {
                Ok(v) => v,
                Err(e) => {
                    err = Some(e);
                    return f64::INFINITY;
                }
            };
            let d = self.kerma_with(&f1, &g, to, false);
            if d.is_infinite() || d0.is_infinite() {
                f64::INFINITY
            } else {
                math::pow(0.5 - d / d0, 2.0)
            }
        });
        match err {
            Some(e) => Err(e),
            None => Ok(t),
        }
    }

    pub fn std_results(&mut self, to: Kerma) -> Result<StandardResults> {
        let g = self.geometry;
        let f = self.filtration.clone();
        let spk = self.spk_with(&f, &g);
        let flu = self.flu_with(&f, &g);
        let kerma = self.kerma_with(&f, &g, to, false);
        let emean = self.emean_with(&f, &g);
        let hvl_1_al = self.thickness_for_fraction(&g, "Al", 0.5, to)?;
        let hvl_2_al = self.thickness_for_fraction(&g, "Al", 0.25, to)? - hvl_1_al;
        let eeff_al = self.eeff_with(&g, "Al", to)?;
        let hvl_1_cu = self.thickness_for_fraction(&g, "Cu", 0.5, to)?;
        let hvl_2_cu = self.thickness_for_fraction(&g, "Cu", 0.25, to)? - hvl_1_cu;
        let eeff_cu = self.eeff_with(&g, "Cu", to)?;
        Ok(StandardResults {
            k: self.k.clone(),
            spk,
            kerma,
            flu,
            emean,
            hvl_1_al,
            hvl_2_al,
            hc_al: hvl_1_al / hvl_2_al,
            eeff_al,
            hvl_1_cu,
            hvl_2_cu,
            hc_cu: hvl_1_cu / hvl_2_cu,
            eeff_cu,
        })
    }
}

pub(crate) fn resolve_open(p: &Params) -> Result<Option<Arc<OpenData>>> {
    match p.tables {
        Tables::Open => Ok(Some(p.open.clone().ok_or_else(|| {
            Error::input(
                "open data is required: set Params::open, or Params::tables = Tables::SpekPy for SpekPy's own tables",
            )
        })?)),
        Tables::SpekPy => Ok(None),
    }
}

fn emitted(
    emission: &Emission,
    surface: &Surface,
    surface_cm: f64,
    nk: usize,
    g: &Geometry,
    alpp: f64,
    bet: f64,
) -> Vec<f64> {
    let (bf, cf) = (g.brem as u8 as f64, g.char as u8 as f64);
    let rough = surface_cm > 0.0 && !surface.mu_brem.is_empty();
    let path = match emission {
        Emission::Depth { .. } => {
            math::sqrt(1.0 + math::pow(math::tan(bet), 2.0) + math::pow(math::tan(alpp), 2.0))
        }
        Emission::Summed { .. } => surface.summed_path,
    };
    let layer = |mu: &[f64], i: usize| {
        if rough {
            math::exp(-mu[i] * surface_cm * path)
        } else {
            1.0
        }
    };
    match emission {
        Emission::Depth {
            brem_kt,
            char_kt,
            t,
            t_char,
            filt,
            filt_char,
        } => {
            let ft =
                math::sqrt(1.0 + math::pow(math::tan(bet), 2.0) + math::pow(math::tan(alpp), 2.0));
            let (nt, ntc) = (t.len(), t_char.len());
            (0..nk)
                .map(|i| {
                    let b: Vec<f64> = (0..nt)
                        .map(|j| brem_kt[i * nt + j] * math::exp(-filt[i * nt + j] * ft))
                        .collect();
                    let c: Vec<f64> = (0..ntc)
                        .map(|j| char_kt[i * ntc + j] * math::exp(-filt_char[i * ntc + j] * ft))
                        .collect();
                    if rough {
                        numeric::trapz(&b, t) * bf * layer(&surface.mu_brem, i)
                            + numeric::trapz(&c, t_char) * cf * layer(&surface.mu_char, i)
                    } else {
                        numeric::trapz(&b, t) * bf + numeric::trapz(&c, t_char) * cf
                    }
                })
                .collect()
        }
        Emission::Summed { brem_k, char_k } => (0..nk)
            .map(|i| {
                if rough {
                    brem_k[i] * bf * layer(&surface.mu_brem, i)
                        + char_k[i] * cf * layer(&surface.mu_char, i)
                } else {
                    brem_k[i] * bf + char_k[i] * cf
                }
            })
            .collect(),
    }
}

fn gaussian_filter(v: &[f64], sigma: f64) -> Vec<f64> {
    let radius = (4.0 * sigma + 0.5) as i64;
    let s2 = sigma * sigma;
    let phi: Vec<f64> = (-radius..=radius)
        .map(|x| math::exp(-0.5 / s2 * (x * x) as f64))
        .collect();
    let total = numeric::sum(&phi);
    let w: Vec<f64> = phi.iter().map(|p| p / total).collect();
    let r = radius as usize;
    let n = v.len() as i64;
    let at = |i: i64| if i < 0 || i >= n { 0.0 } else { v[i as usize] };
    (0..n)
        .map(|i| {
            let mut o = at(i) * w[r];
            for jj in (1..=radius).rev() {
                o += (at(i - jj) + at(i + jj)) * w[r - jj as usize];
            }
            o
        })
        .collect()
}

fn output_arrays(k: &[f64], spk: &[f64], edges: bool, addend: bool) -> (Vec<f64>, Vec<f64>) {
    let dk = k[1] - k[0];
    let (mut kp, mut sp) = (k.to_vec(), spk.to_vec());
    if addend {
        kp.push(k[k.len() - 1] + dk);
        sp.push(0.0);
    }
    if !edges {
        return (kp, sp);
    }
    let s_out: Vec<f64> = sp.iter().flat_map(|&s| [s, s]).collect();
    let mut k_out: Vec<f64> = kp
        .iter()
        .map(|&x| x - dk * 0.5)
        .chain(kp.iter().map(|&x| x + dk * 0.5))
        .collect();
    k_out.sort_by(f64::total_cmp);
    (k_out, s_out)
}
