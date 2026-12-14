use crate::aniso::{Angular, BremSource, Emission, Surface, Target};
use crate::beam::{
    resolve_open, Beam, External, Geometry, Kerma, Params, Physics, Reference, Refinements, Tables,
};
use crate::error::{Error, Result};
use crate::math;
use crate::open::OpenData;
use crate::tables::{DataDir, Material, MuSource};
use serde_json::{json, Map, Value};
use std::path::Path;
use std::sync::Arc;

const ELECTRON_CHARGE: f64 = 1.602e-19;

fn read_columns(path: &Path, delimiter: Option<char>) -> Result<Vec<Vec<f64>>> {
    let text = std::fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
    let mut rows = Vec::new();
    for (n, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = match delimiter {
            Some(d) => line.split(d).collect(),
            None => line.split_whitespace().collect(),
        };
        let row = fields
            .iter()
            .map(|f| f.trim().parse::<f64>())
            .collect::<std::result::Result<Vec<f64>, _>>()
            .map_err(|_| Error::format(path, &format!("line {}: not a number", n + 1)))?;
        rows.push(row);
    }
    let width = rows.first().map(|r| r.len()).unwrap_or(0);
    if !(width == 2 || width == 3) || rows.iter().any(|r| r.len() != width) {
        return Err(Error::format(path, "expected 2 or 3 columns on every line"));
    }
    Ok(rows)
}

fn sci(x: f64) -> String {
    if !x.is_finite() {
        return format!("{x}");
    }
    let s = format!("{x:.8e}");
    let (mantissa, exponent) = s.split_once('e').unwrap_or((&s, "0"));
    let e: i32 = exponent.parse().unwrap_or(0);
    format!("{mantissa}e{}{:02}", if e < 0 { '-' } else { '+' }, e.abs())
}

fn number(v: &Value) -> Option<f64> {
    v.as_f64()
}

fn opt(v: f64) -> Value {
    if v.is_finite() {
        json!(v)
    } else {
        Value::Null
    }
}

impl Beam {
    pub fn from_spectrum_file(
        data: DataDir,
        path: impl AsRef<Path>,
        delimiter: Option<char>,
        z: f64,
        mas: f64,
        base: Params,
    ) -> Result<Self> {
        let path = path.as_ref();
        if !(z.is_finite() && z != 0.0 && mas > 0.0) {
            return Err(Error::input(
                "z must be finite and non-zero, and mas positive",
            ));
        }
        if base.refine.anode_roughness_um != 0.0 || base.refine.angular != Angular::SpekPy {
            return Err(Error::Unsupported(
                "anode roughness and angular models apply to modelled beams, not imported spectra"
                    .into(),
            ));
        }
        let rows = read_columns(path, delimiter)?;
        let (mut k, mut brem, mut char) = (Vec::new(), Vec::new(), Vec::new());
        for r in &rows {
            if r[0] > 1.0 {
                k.push(r[0]);
                if r.len() == 3 {
                    char.push(r[2]);
                    brem.push(r[1] - r[2]);
                } else {
                    char.push(0.0);
                    brem.push(r[1]);
                }
            }
        }
        if k.len() < 2 {
            return Err(Error::format(path, "fewer than two energies above 1 keV"));
        }
        let dk = k[1] - k[0];
        let electrons = mas * 1.0e-3 / ELECTRON_CHARGE;
        let z2 = math::pow(z, 2.0);
        let brem_k: Vec<f64> = brem.iter().map(|b| b * z2 / electrons).collect();
        let char_k: Vec<f64> = char.iter().map(|c| c * z2 / electrons).collect();
        let kvp = k.iter().copied().fold(f64::MIN, f64::max) + 0.5 * dk;
        let open = resolve_open(&base)?;
        let physics = base.physics.unwrap_or(Physics::Casim);
        let brem_source = base.brem_source.unwrap_or(BremSource::BremsLib);
        let params = Params {
            kvp: Some(kvp),
            th: None,
            dk,
            geometry: Geometry {
                x: 0.0,
                y: 0.0,
                z,
                mas,
                brem: true,
                char: true,
                obli: true,
            },
            ..base
        };
        let mut b = Beam::assemble(
            data,
            params,
            open,
            kvp,
            f64::NAN,
            physics,
            brem_source,
            k,
            Emission::Summed { brem_k, char_k },
            Surface::default(),
        )?;
        b.external = Some(External {
            path: path.display().to_string(),
            delimiter,
        });
        Ok(b)
    }

    pub fn export_spectrum(
        &mut self,
        path: impl AsRef<Path>,
        delimiter: &str,
        comment: Option<&str>,
    ) -> Result<()> {
        let path = path.as_ref();
        let r = self.std_results(Kerma::Air)?;
        let characteristic = self.spk_at(&Geometry {
            brem: false,
            ..self.geometry
        });
        let g = self.geometry;
        let p = &self.params;
        let mut h = vec![
            "Header Begin".to_string(),
            format!("Spectrix {} exported spectrum", env!("CARGO_PKG_VERSION")),
        ];
        if let Some(c) = comment {
            h.push(format!("Comment: {c}"));
        }
        h.push("Inputs".into());
        h.push("------".into());
        h.push(format!("Tube voltage: {} kV", self.kvp));
        h.push(format!("Anode angle: {} degrees", self.th));
        h.push(format!("Target: {}", p.targ.symbol()));
        h.push(format!("Bin width: {} keV", self.dk));
        h.push(format!("Physics: {}", self.physics.name()));
        h.push(format!("Data tables: {}", p.tables.name()));
        h.push(format!(
            "Bremsstrahlung cross-section: {}",
            self.brem_source.name()
        ));
        if let Some(e) = &self.external {
            h.push(format!("External spectrum: {}", e.path));
        }
        h.push(format!("Position x, y, z: {}, {}, {} cm", g.x, g.y, g.z));
        h.push(format!("Tube load: {} mAs", g.mas));
        h.push(format!(
            "Bremsstrahlung: {}, characteristic: {}, obliquity: {}",
            g.brem, g.char, g.obli
        ));
        for (name, t) in self.filters() {
            h.push(format!("Filter: {name} {t} mm"));
        }
        h.push("Outputs".into());
        h.push("-------".into());
        h.push(format!("Air kerma: {} uGy", r.kerma));
        h.push(format!("Fluence: {} photons cm^-2", r.flu));
        h.push(format!("Mean energy: {} keV", r.emean));
        h.push(format!(
            "HVL1 Al: {} mm, HVL2 Al: {} mm, HC Al: {}, effective energy Al: {} keV",
            r.hvl_1_al, r.hvl_2_al, r.hc_al, r.eeff_al
        ));
        h.push(format!(
            "HVL1 Cu: {} mm, HVL2 Cu: {} mm, HC Cu: {}, effective energy Cu: {} keV",
            r.hvl_1_cu, r.hvl_2_cu, r.hc_cu, r.eeff_cu
        ));
        h.push("Spectrum Units:".into());
        h.push("[keV], [Photons keV^-1 cm^-2], [Photons keV^-1 cm^-2]".into());
        let count = h.len() + 1;
        h.push(format!("Header End: {count} lines"));
        let mut out = String::new();
        for line in &h {
            out.push_str("# ");
            out.push_str(line);
            out.push('\n');
        }
        for ((k, s), c) in r.k.iter().zip(&r.spk).zip(&characteristic) {
            out.push_str(&[sci(*k), sci(*s), sci(*c)].join(delimiter));
            out.push('\n');
        }
        std::fs::write(path, out).map_err(|e| Error::io(path, e))
    }

    pub fn save_state(&self, path: impl AsRef<Path>, comment: Option<&str>) -> Result<()> {
        let path = path.as_ref();
        let p = &self.params;
        let g = self.geometry;
        let (ref_kerma, ref_flu) = match self.reference {
            Some(Reference::Kerma(v)) => (json!(v), Value::Null),
            Some(Reference::Flu(v)) => (Value::Null, json!(v)),
            None => (Value::Null, Value::Null),
        };
        let external = match &self.external {
            Some(e) => json!({
                "external_spectrum": e.path,
                "ext_delim": e.delimiter.map(|d| d.to_string()),
                "ext_z": g.z,
                "ext_mas": g.mas,
            }),
            None => {
                json!({ "external_spectrum": null, "ext_delim": null, "ext_z": null, "ext_mas": null })
            }
        };
        let materials: Map<String, Value> = self
            .materials
            .iter()
            .map(|(name, m)| (name.clone(), m.to_json(name, None)))
            .collect();
        let state = json!({
            "file_information": {
                "file_name": path.file_name().map(|n| n.to_string_lossy().to_string()),
                "file_type": "state_usr",
                "spectrix_version": env!("CARGO_PKG_VERSION"),
                "comment": comment,
            },
            "external_spectrum": external,
            "model_parameters": {
                "kvp": self.kvp,
                "th": opt(self.th),
                "dk": self.dk,
                "shift": p.shift,
                "physics": self.physics.name(),
                "mu_data_source": p.mu_data_source.unwrap_or(MuSource::Pene).prefix(),
                "targ": p.targ.symbol(),
                "thick": p.thick,
                "trans": p.trans,
                "tables": p.tables.name(),
                "brem_source": self.brem_source.name(),
                "angular": p.refine.angular.name(),
                "anode_roughness_um": p.refine.anode_roughness_um,
                "radiative_loss": p.refine.radiative_loss,
            },
            "spectrum_parameters": {
                "x": g.x,
                "y": g.y,
                "z": g.z,
                "mas": g.mas,
                "ref_kerma": ref_kerma,
                "ref_flu": ref_flu,
                "brem": g.brem,
                "char": g.char,
                "obli": g.obli,
            },
            "filters": self.filters().iter().map(|(n, t)| json!([n, t])).collect::<Vec<_>>(),
            "materials": materials,
        });
        let text = serde_json::to_string_pretty(&state)
            .map_err(|e| Error::format(path, &e.to_string()))?;
        std::fs::write(path, text).map_err(|e| Error::io(path, e))
    }

    pub fn load_state(
        data: DataDir,
        path: impl AsRef<Path>,
        open: Option<Arc<OpenData>>,
    ) -> Result<Self> {
        let path = path.as_ref();
        let text = std::fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
        let v: Value =
            serde_json::from_str(&text).map_err(|e| Error::format(path, &e.to_string()))?;
        let mp = &v["model_parameters"];
        let sp = &v["spectrum_parameters"];
        let str_of = |x: &Value| x.as_str().map(str::to_string);
        let tables = match str_of(&mp["tables"]) {
            Some(t) => Tables::parse(&t)?,
            None if open.is_some() => Tables::Open,
            None => Tables::SpekPy,
        };
        let geometry = Geometry {
            x: number(&sp["x"]).unwrap_or(0.0),
            y: number(&sp["y"]).unwrap_or(0.0),
            z: number(&sp["z"]).unwrap_or(100.0),
            mas: number(&sp["mas"]).unwrap_or(1.0),
            brem: sp["brem"].as_bool().unwrap_or(true),
            char: sp["char"].as_bool().unwrap_or(true),
            obli: sp["obli"].as_bool().unwrap_or(true),
        };
        let params = Params {
            kvp: number(&mp["kvp"]),
            th: number(&mp["th"]),
            dk: number(&mp["dk"]).unwrap_or(0.5),
            physics: str_of(&mp["physics"])
                .map(|s| Physics::parse(&s))
                .transpose()?,
            mu_data_source: str_of(&mp["mu_data_source"])
                .map(|s| MuSource::parse(&s))
                .transpose()?,
            targ: str_of(&mp["targ"])
                .map(|s| Target::parse(&s))
                .transpose()?
                .unwrap_or(Target::W),
            shift: number(&mp["shift"]),
            thick: number(&mp["thick"]),
            trans: mp["trans"].as_bool().unwrap_or(false),
            brem_source: str_of(&mp["brem_source"])
                .map(|s| BremSource::parse(&s))
                .transpose()?,
            tables,
            open,
            geometry,
            refine: Refinements {
                angular: str_of(&mp["angular"])
                    .map(|s| Angular::parse(&s))
                    .transpose()?
                    .unwrap_or_default(),
                anode_roughness_um: number(&mp["anode_roughness_um"]).unwrap_or(0.0),
                radiative_loss: mp["radiative_loss"].as_bool().unwrap_or(false),
            },
        };
        let ext = &v["external_spectrum"];
        let mut b = match str_of(&ext["external_spectrum"]) {
            Some(file) => {
                let delimiter = str_of(&ext["ext_delim"]).and_then(|d| d.chars().next());
                let z = number(&ext["ext_z"]).unwrap_or(geometry.z);
                let mas = number(&ext["ext_mas"]).unwrap_or(geometry.mas);
                Beam::from_spectrum_file(data, file, delimiter, z, mas, params)?
            }
            None => Beam::new(data, params)?,
        };
        if let Some(m) = v["materials"].as_object() {
            for (name, def) in m {
                b.add_material(name, Material::from_value(path, def)?);
            }
        }
        if let Some(list) = v["filters"].as_array() {
            for f in list {
                let name = f[0]
                    .as_str()
                    .ok_or_else(|| Error::format(path, "filter name"))?;
                let t = f[1]
                    .as_f64()
                    .ok_or_else(|| Error::format(path, "filter thickness"))?;
                b.filter(name, t)?;
            }
        }
        if let Some(r) = number(&sp["ref_kerma"]) {
            b.set_ref_kerma(Some(r));
        } else if let Some(r) = number(&sp["ref_flu"]) {
            b.set_ref_flu(Some(r));
        }
        Ok(b)
    }
}
