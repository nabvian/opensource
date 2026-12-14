use crate::beam::{Beam, Kerma, Params, Reference};
use crate::error::{Error, Result};

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Tolerances {
    pub kvp_kv: f64,
    pub anode_angle_deg: f64,
    pub filter_relative: f64,
    pub anode_roughness_um: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Uncertain {
    pub value: f64,
    pub standard_uncertainty: f64,
    pub contributions: Vec<(&'static str, f64)>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct UncertainResults {
    pub kerma: Uncertain,
    pub hvl_1_al: Uncertain,
    pub hvl_1_cu: Uncertain,
    pub emean: Uncertain,
}

const QUANTITIES: usize = 4;

impl Beam {
    fn rebuilt(&self, params: Params, filter_scale: f64) -> Result<Beam> {
        let mut b = Beam::new(self.data.clone(), params)?;
        for (name, m) in &self.materials {
            b.add_material(name, m.clone());
        }
        for (name, t) in &self.filtration.filters {
            b.filter(name, t * filter_scale)?;
        }
        match self.reference {
            Some(Reference::Kerma(v)) => {
                b.set_ref_kerma(Some(v));
            }
            Some(Reference::Flu(v)) => {
                b.set_ref_flu(Some(v));
            }
            None => {}
        }
        Ok(b)
    }

    fn quantities(&mut self) -> Result<[f64; QUANTITIES]> {
        Ok([
            self.kerma(false, Kerma::Air),
            self.hvl1("Al", Kerma::Air)?,
            self.hvl1("Cu", Kerma::Air)?,
            self.emean(),
        ])
    }

    pub fn uncertainty(&self, tol: &Tolerances) -> Result<UncertainResults> {
        if self.external.is_some() {
            return Err(Error::Unsupported(
                "uncertainty propagation needs a modelled beam, not an imported spectrum".into(),
            ));
        }
        let t = *tol;
        if [
            t.kvp_kv,
            t.anode_angle_deg,
            t.filter_relative,
            t.anode_roughness_um,
        ]
        .iter()
        .any(|v| !(v.is_finite() && *v >= 0.0))
        {
            return Err(Error::input("tolerances must be finite and not negative"));
        }
        let base = self.params.clone();
        let mut nominal = self.rebuilt(base.clone(), 1.0)?;
        let value = nominal.quantities()?;
        let mut contributions: Vec<(&'static str, [f64; QUANTITIES])> = Vec::new();
        let mut central =
            |name: &'static str, delta: f64, make: &dyn Fn(f64) -> (Params, f64)| -> Result<()> {
                if delta == 0.0 {
                    return Ok(());
                }
                let (pp, sp) = make(delta);
                let (pm, sm) = make(-delta);
                let up = self.rebuilt(pp, sp)?.quantities()?;
                let down = self.rebuilt(pm, sm)?.quantities()?;
                let mut c = [0.0; QUANTITIES];
                for i in 0..QUANTITIES {
                    c[i] = 0.5 * (up[i] - down[i]);
                }
                contributions.push((name, c));
                Ok(())
            };
        let kvp = self.kvp;
        let th = self.th;
        let rough = base.refine.anode_roughness_um;
        central("tube voltage", t.kvp_kv, &|d| {
            (
                Params {
                    kvp: Some(kvp + d),
                    ..base.clone()
                },
                1.0,
            )
        })?;
        central("anode angle", t.anode_angle_deg, &|d| {
            (
                Params {
                    th: Some(th + d),
                    ..base.clone()
                },
                1.0,
            )
        })?;
        central("filter thickness", t.filter_relative, &|d| {
            (base.clone(), 1.0 + d)
        })?;
        if t.anode_roughness_um > 0.0 {
            let lo = (rough - t.anode_roughness_um).max(0.0);
            let hi = rough + t.anode_roughness_um;
            let at = |r: f64| {
                let mut p = base.clone();
                p.refine.anode_roughness_um = r;
                p
            };
            let up = self.rebuilt(at(hi), 1.0)?.quantities()?;
            let down = self.rebuilt(at(lo), 1.0)?.quantities()?;
            let span = hi - lo;
            let mut c = [0.0; QUANTITIES];
            for i in 0..QUANTITIES {
                c[i] = (up[i] - down[i]) / span * t.anode_roughness_um;
            }
            contributions.push(("anode roughness", c));
        }
        let pack = |i: usize| Uncertain {
            value: value[i],
            standard_uncertainty: contributions
                .iter()
                .map(|(_, c)| c[i] * c[i])
                .sum::<f64>()
                .sqrt(),
            contributions: contributions.iter().map(|(n, c)| (*n, c[i])).collect(),
        };
        Ok(UncertainResults {
            kerma: pack(0),
            hvl_1_al: pack(1),
            hvl_1_cu: pack(2),
            emean: pack(3),
        })
    }
}
