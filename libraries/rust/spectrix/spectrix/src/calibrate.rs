use crate::beam::{Beam, Kerma, Params};
use crate::error::{Error, Result};
use crate::numeric;
use crate::tables::{DataDir, Material};

#[derive(Clone, Debug)]
pub struct HvlMeasurement {
    pub params: Params,
    pub filters: Vec<(String, f64)>,
    pub materials: Vec<(String, Material)>,
    pub hvl_material: String,
    pub hvl_mm: f64,
}

impl HvlMeasurement {
    pub fn beam(&self, data: &DataDir) -> Result<Beam> {
        let mut b = Beam::new(data.clone(), self.params.clone())?;
        for (name, m) in &self.materials {
            b.add_material(name, m.clone());
        }
        for (name, t) in &self.filters {
            b.filter(name, *t)?;
        }
        Ok(b)
    }

    pub fn model(&self, data: &DataDir, anode_roughness_um: f64) -> Result<f64> {
        let mut b = self.beam(data)?;
        b.set_anode_roughness(anode_roughness_um)?;
        b.hvl1(&self.hvl_material, Kerma::Air)
    }
}

#[derive(Clone, Debug)]
pub struct RoughnessFit {
    pub anode_roughness_um: f64,
    pub residuals: Vec<f64>,
    pub rms: f64,
}

pub fn fit_anode_roughness(
    data: &DataDir,
    measurements: &[HvlMeasurement],
    max_um: f64,
) -> Result<RoughnessFit> {
    if measurements.is_empty() {
        return Err(Error::input("at least one HVL measurement is required"));
    }
    if !(max_um > 0.0 && max_um.is_finite()) {
        return Err(Error::input("the roughness search limit must be positive"));
    }
    if measurements.iter().any(|m| !(m.hvl_mm > 0.0)) {
        return Err(Error::input("measured HVLs must be positive"));
    }
    let mut beams = measurements
        .iter()
        .map(|m| m.beam(data))
        .collect::<Result<Vec<_>>>()?;
    let mut residuals = |d: f64| -> Result<Vec<f64>> {
        beams
            .iter_mut()
            .zip(measurements)
            .map(|(b, m)| {
                b.set_anode_roughness(d)?;
                Ok(b.hvl1(&m.hvl_material, Kerma::Air)? / m.hvl_mm - 1.0)
            })
            .collect()
    };
    let mut err = None;
    let d = numeric::bounded(
        |d| match residuals(d) {
            Ok(r) => r.iter().map(|v| v * v).sum(),
            Err(e) => {
                err.get_or_insert(e);
                f64::INFINITY
            }
        },
        0.0,
        max_um,
    );
    if let Some(e) = err {
        return Err(e);
    }
    let r = residuals(d)?;
    let rms = (r.iter().map(|v| v * v).sum::<f64>() / r.len() as f64).sqrt();
    Ok(RoughnessFit {
        anode_roughness_um: d,
        residuals: r,
        rms,
    })
}
