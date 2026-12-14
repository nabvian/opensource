use crate::error::{Error, Result};
use crate::math;
use crate::npz::Npz;
use crate::numeric;
use serde_json::Value;
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

#[derive(Clone, Debug)]
pub struct DataDir {
    root: PathBuf,
    mu_cache: Arc<Mutex<HashMap<MuSource, Arc<MuTable>>>>,
}

impl DataDir {
    pub fn new(root: impl Into<PathBuf>) -> Result<Self> {
        let root = root.into();
        if !root.join("tables").is_dir() {
            return Err(Error::Io(format!("{}: no 'tables' folder", root.display())));
        }
        Ok(Self {
            root,
            mu_cache: Arc::default(),
        })
    }

    pub fn root(&self) -> &Path {
        &self.root
    }

    pub(crate) fn advanced(&self, name: &str) -> Result<Npz> {
        Npz::open(self.root.join("tables").join("advanced").join(name))
    }

    fn find(&self, name: &str, ext: &str, dirs: &[&str]) -> Result<PathBuf> {
        let file = format!("{name}{ext}");
        dirs.iter()
            .map(|d| self.root.join(d).join(&file))
            .find(|p| p.is_file())
            .ok_or_else(|| Error::input(format!("'{name}' not found in {}", dirs.join(", "))))
    }

    pub fn material(&self, name: &str) -> Result<Material> {
        let path = self.find(name, ".comp", &["matl_usr", "matl_def"])?;
        Material::from_json(&path, &read_json(&path)?)
    }

    pub fn save_material(
        &self,
        name: &str,
        m: &Material,
        comment: Option<&str>,
    ) -> Result<PathBuf> {
        let dir = self.root.join("matl_usr");
        std::fs::create_dir_all(&dir).map_err(|e| Error::io(&dir, e))?;
        let path = dir.join(format!("{name}.comp"));
        let text = serde_json::to_string_pretty(&m.to_json(name, comment))
            .map_err(|e| Error::format(&path, &e.to_string()))?;
        std::fs::write(&path, text).map_err(|e| Error::io(&path, e))?;
        Ok(path)
    }

    pub fn preset(&self, name: &str) -> Result<Preset> {
        let path = self.find(name, ".state", &["state_def", "state_usr"])?;
        Preset::from_json(&path, &read_json(&path)?)
    }

    pub fn mu(&self, source: MuSource) -> Result<Arc<MuTable>> {
        if let Some(t) = self
            .mu_cache
            .lock()
            .ok()
            .and_then(|c| c.get(&source).cloned())
        {
            return Ok(t);
        }
        let path = self
            .root
            .join("tables")
            .join(format!("{}_mu.dat", source.prefix()));
        let t = Arc::new(MuTable::from_json(&path, &read_json(&path)?)?);
        if let Ok(mut c) = self.mu_cache.lock() {
            c.insert(source, t.clone());
        }
        Ok(t)
    }

    pub fn muen(&self, source: MuSource, medium: Medium) -> Result<MuenTable> {
        let path = self.root.join("tables").join(format!(
            "{}_muen_{}.dat",
            source.prefix(),
            medium.name()
        ));
        MuenTable::from_json(&path, &read_json(&path)?, medium)
    }
}

fn read_json(path: &Path) -> Result<Value> {
    let text = std::fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
    serde_json::from_str(&text).map_err(|e| Error::format(path, &e.to_string()))
}

fn num(v: &Value, path: &Path, what: &str) -> Result<f64> {
    v.as_f64()
        .ok_or_else(|| Error::format(path, &format!("'{what}' is not a number")))
}

fn num_list(v: &Value, path: &Path, what: &str) -> Result<Vec<f64>> {
    v.as_array()
        .ok_or_else(|| Error::format(path, &format!("'{what}' is not a list")))?
        .iter()
        .map(|x| num(x, path, what))
        .collect()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum MuSource {
    Pene,
    Nist,
}

impl MuSource {
    pub fn prefix(self) -> &'static str {
        match self {
            MuSource::Pene => "pene",
            MuSource::Nist => "nist",
        }
    }

    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "pene" => Ok(MuSource::Pene),
            "nist" => Ok(MuSource::Nist),
            _ => Err(Error::input(format!(
                "mu_data_source '{s}' (expected 'pene' or 'nist')"
            ))),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Medium {
    Air,
    Water,
}

impl Medium {
    pub fn name(self) -> &'static str {
        match self {
            Medium::Air => "air",
            Medium::Water => "water",
        }
    }
}

#[derive(Clone, Debug)]
struct LogTable {
    ln_e: Vec<f64>,
    ln_v: Vec<f64>,
}

impl LogTable {
    fn new(e_mev: &[f64], v: &[f64]) -> Self {
        Self {
            ln_e: e_mev.iter().map(|&e| math::ln(e * 1.0e3)).collect(),
            ln_v: v.iter().map(|&x| math::ln(x)).collect(),
        }
    }

    fn eval(&self, k: f64) -> f64 {
        numeric::log_interp(k, &self.ln_e, &self.ln_v)
    }
}

#[derive(Clone, Debug)]
pub struct MuTable {
    elements: Vec<LogTable>,
}

impl MuTable {
    fn from_json(path: &Path, v: &Value) -> Result<Self> {
        let e = v["photon energy"]
            .as_array()
            .ok_or_else(|| Error::format(path, "no photon energy"))?;
        let m = v["mu_over_rho"]
            .as_array()
            .ok_or_else(|| Error::format(path, "no mu_over_rho"))?;
        let elements = e
            .iter()
            .zip(m)
            .map(|(e, m)| {
                Ok(LogTable::new(
                    &num_list(e, path, "photon energy")?,
                    &num_list(m, path, "mu_over_rho")?,
                ))
            })
            .collect::<Result<_>>()?;
        Ok(Self { elements })
    }

    pub fn mu_over_rho(&self, z: u32, k: &[f64]) -> Result<Vec<f64>> {
        let t = self
            .elements
            .get((z as usize).wrapping_sub(1))
            .ok_or_else(|| Error::input(format!("no attenuation data for Z = {z}")))?;
        Ok(k.iter().map(|&x| t.eval(x)).collect())
    }

    pub fn mu_composition(&self, m: &Material, k: &[f64]) -> Result<Vec<f64>> {
        let mut total = vec![0.0; k.len()];
        for (i, &(z, w)) in m.elements.iter().enumerate() {
            let mu = self.mu_over_rho(z, k)?;
            for (t, x) in total.iter_mut().zip(mu) {
                let term = w * x;
                if i == 0 {
                    *t = term;
                } else {
                    *t += term;
                }
            }
        }
        Ok(total.into_iter().map(|x| x * m.density).collect())
    }
}

#[derive(Clone, Debug)]
pub struct MuenTable {
    table: LogTable,
}

impl MuenTable {
    fn from_json(path: &Path, v: &Value, medium: Medium) -> Result<Self> {
        let e = num_list(&v["photon energy"], path, "photon energy")?;
        let m = num_list(
            &v[format!("muen_over_rho_{}", medium.name()).as_str()],
            path,
            "muen_over_rho",
        )?;
        Ok(Self {
            table: LogTable::new(&e, &m),
        })
    }

    pub fn eval(&self, k: &[f64]) -> Vec<f64> {
        k.iter().map(|&x| self.table.eval(x)).collect()
    }
}

#[derive(Clone, Debug)]
pub struct Material {
    pub density: f64,
    pub elements: Vec<(u32, f64)>,
}

impl Material {
    pub fn from_formula(
        formula: &str,
        density: f64,
        atomic_mass: impl Fn(u32) -> Result<f64>,
    ) -> Result<Self> {
        if !(density > 0.0) {
            return Err(Error::input("density must be positive"));
        }
        let atoms = crate::elements::parse_formula(formula)?;
        let mut mass = Vec::with_capacity(atoms.len());
        for (z, n) in atoms {
            mass.push((z, n * atomic_mass(z)?));
        }
        let total: f64 = mass.iter().map(|m| m.1).sum();
        Ok(Self {
            density,
            elements: mass.into_iter().map(|(z, m)| (z, m / total)).collect(),
        })
    }

    pub fn to_json(&self, name: &str, comment: Option<&str>) -> Value {
        serde_json::json!({
            "file_information": {
                "file_name": format!("{name}.comp"),
                "file_type": "matl_usr",
                "spectrix_version": env!("CARGO_PKG_VERSION"),
                "comment": comment,
            },
            "composition": {
                "density": self.density,
                "number_of_elements": self.elements.len(),
                "elements": self.elements.iter().map(|&(z, w)| serde_json::json!([z, w])).collect::<Vec<_>>(),
            }
        })
    }

    pub(crate) fn from_value(path: &Path, v: &Value) -> Result<Self> {
        Self::from_json(path, v)
    }

    fn from_json(path: &Path, v: &Value) -> Result<Self> {
        let c = &v["composition"];
        let density = num(&c["density"], path, "density")?;
        let elements = c["elements"]
            .as_array()
            .ok_or_else(|| Error::format(path, "no elements"))?
            .iter()
            .map(|e| {
                let z = num(&e[0], path, "atomic number")? as u32;
                Ok((z, num(&e[1], path, "weight")?))
            })
            .collect::<Result<_>>()?;
        Ok(Self { density, elements })
    }
}

#[derive(Clone, Debug)]
pub struct Preset {
    pub kvp: f64,
    pub th: f64,
    pub dk: f64,
    pub physics: String,
    pub mu_data_source: String,
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub mas: f64,
    pub brem: bool,
    pub char: bool,
    pub obli: bool,
    pub filters: Vec<(String, f64)>,
    pub reference: Vec<(String, f64)>,
    pub comment: Option<String>,
}

impl Preset {
    fn from_json(path: &Path, v: &Value) -> Result<Self> {
        let mp = &v["model_parameters"];
        let sp = &v["spectrum_parameters"];
        let filters = v["filters"]
            .as_array()
            .ok_or_else(|| Error::format(path, "no filters"))?
            .iter()
            .map(|f| {
                let name = f[0]
                    .as_str()
                    .ok_or_else(|| Error::format(path, "filter name"))?
                    .to_string();
                Ok((name, num(&f[1], path, "filter thickness")?))
            })
            .collect::<Result<_>>()?;
        let reference = v["reference_values"]
            .as_object()
            .map(|o| {
                o.iter()
                    .filter_map(|(k, x)| x.as_f64().map(|x| (k.clone(), x)))
                    .collect()
            })
            .unwrap_or_default();
        Ok(Self {
            kvp: num(&mp["kvp"], path, "kvp")?,
            th: num(&mp["th"], path, "th")?,
            dk: num(&mp["dk"], path, "dk")?,
            physics: mp["physics"].as_str().unwrap_or("casim").to_string(),
            mu_data_source: mp["mu_data_source"].as_str().unwrap_or("pene").to_string(),
            x: num(&sp["x"], path, "x")?,
            y: num(&sp["y"], path, "y")?,
            z: num(&sp["z"], path, "z")?,
            mas: num(&sp["mas"], path, "mas")?,
            brem: sp["brem"].as_bool().unwrap_or(true),
            char: sp["char"].as_bool().unwrap_or(true),
            obli: sp["obli"].as_bool().unwrap_or(true),
            filters,
            reference,
            comment: v["file_information"]["comment"]
                .as_str()
                .map(str::to_string),
        })
    }
}
