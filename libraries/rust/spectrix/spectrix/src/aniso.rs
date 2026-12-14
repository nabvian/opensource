use crate::error::{Error, Result};
use crate::math::{self, PI};
use crate::npz::Npz;
use crate::numeric::{self, Grid, LinearExtrap, QuadSpline, Rgi2, Tap};
use crate::open::{AngularTable, Element, OpenData};
use crate::tables::DataDir;
use std::sync::Arc;

const ME: f64 = 510.9989;
const RE: f64 = 2.81794e-13;
const C_LIGHT: f64 = 2.998e10;
const RESOLUTION: f64 = 1e-15;
const N_THETA_E: usize = 500;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Target {
    W,
    Mo,
    Rh,
    Cr,
    Cu,
    Ag,
    Au,
}

impl Target {
    pub fn parse(s: &str) -> Result<Self> {
        Ok(match s {
            "W" => Target::W,
            "Mo" => Target::Mo,
            "Rh" => Target::Rh,
            "Cr" => Target::Cr,
            "Cu" => Target::Cu,
            "Ag" => Target::Ag,
            "Au" => Target::Au,
            _ => {
                return Err(Error::input(format!(
                    "target '{s}' (expected Cr, Cu, Mo, Rh, Ag, W or Au)"
                )))
            }
        })
    }

    pub fn symbol(self) -> &'static str {
        match self {
            Target::W => "W",
            Target::Mo => "Mo",
            Target::Rh => "Rh",
            Target::Cr => "Cr",
            Target::Cu => "Cu",
            Target::Ag => "Ag",
            Target::Au => "Au",
        }
    }

    pub fn z(self) -> u32 {
        match self {
            Target::W => 74,
            Target::Mo => 42,
            Target::Rh => 45,
            Target::Cr => 24,
            Target::Cu => 29,
            Target::Ag => 47,
            Target::Au => 79,
        }
    }

    pub fn amu(self) -> f64 {
        match self {
            Target::W => 183.84,
            Target::Mo => 95.95,
            Target::Rh => 102.905,
            Target::Cr => 51.9961,
            Target::Cu => 63.546,
            Target::Ag => 107.8682,
            Target::Au => 196.966569,
        }
    }

    pub fn kvp_range(self) -> (f64, f64) {
        match self {
            Target::W => (10.0, 500.0),
            _ => (10.0, 50.0),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Shape {
    Kqp,
    Sim,
    Uni,
    Casim,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BremSource {
    Nist,
    Classical,
    BremsLib,
}

impl BremSource {
    pub fn name(self) -> &'static str {
        match self {
            BremSource::Nist => "nist",
            BremSource::Classical => "classical",
            BremSource::BremsLib => "bremslib",
        }
    }

    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "nist" => Ok(BremSource::Nist),
            "classical" => Ok(BremSource::Classical),
            "bremslib" => Ok(BremSource::BremsLib),
            _ => Err(Error::input(format!(
                "brem_source '{s}' (expected 'bremslib', 'nist' or 'classical')"
            ))),
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Angular {
    #[default]
    SpekPy,
    PartialWave,
}

impl Angular {
    pub fn name(self) -> &'static str {
        match self {
            Angular::SpekPy => "spekpy",
            Angular::PartialWave => "partial-wave",
        }
    }

    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "spekpy" => Ok(Angular::SpekPy),
            "partial-wave" => Ok(Angular::PartialWave),
            _ => Err(Error::input(format!(
                "angular '{s}' (expected 'spekpy' or 'partial-wave')"
            ))),
        }
    }
}

fn escape_depths(inp: &Input, x: &[f64], thick: Option<f64>) -> Vec<f64> {
    match (inp.trans, thick) {
        (true, Some(th)) => x.iter().map(|&v| th - v).collect(),
        _ => x.to_vec(),
    }
}

#[derive(Clone, Debug, Default)]
pub struct Surface {
    pub mu_brem: Vec<f64>,
    pub mu_char: Vec<f64>,
    pub summed_path: f64,
}

pub struct Input<'a> {
    pub target: Target,
    pub shape: Shape,
    pub diffuse: bool,
    pub brsrc: BremSource,
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub k: &'a [f64],
    pub th: f64,
    pub kvp: f64,
    pub thick_um: Option<f64>,
    pub trans: bool,
    pub open: Option<&'a OpenData>,
    pub angular: Angular,
}

#[derive(Clone, Debug)]
pub enum Emission {
    Depth {
        brem_kt: Vec<f64>,
        char_kt: Vec<f64>,
        t: Vec<f64>,
        t_char: Vec<f64>,
        filt: Vec<f64>,
        filt_char: Vec<f64>,
    },
    Summed {
        brem_k: Vec<f64>,
        char_k: Vec<f64>,
    },
}

enum MacSource {
    Table(LinearExtrap),
    Open(Arc<Element>, bool),
}

struct Attenuation {
    source: MacSource,
    rho: f64,
}

impl Attenuation {
    fn load(data: &DataDir, z: u32, rayleigh: bool, open: Option<&OpenData>) -> Result<Self> {
        let name = if rayleigh {
            format!("MassAttCoeff_Z{z}.npz")
        } else {
            format!("MassAttCoeff_Z{z}_woRa.npz")
        };
        let f = data.advanced(&name)?;
        let source = match open {
            Some(o) => MacSource::Open(o.element(z)?, rayleigh),
            None => MacSource::Table(LinearExtrap::new(
                f.get("logk")?.f64(),
                f.get("logmac")?.f64(),
            )),
        };
        Ok(Self {
            source,
            rho: f.get("rho")?.scalar(),
        })
    }

    fn mac(&self, k: f64) -> f64 {
        match &self.source {
            MacSource::Table(t) => math::exp(t.eval(math::ln(k))),
            MacSource::Open(el, rayleigh) => el.mu_over_rho(k, *rayleigh),
        }
    }
}

fn csda_range_gcm2(data: &DataDir, z: u32, e0: f64) -> Result<f64> {
    let f = data.advanced("CSDA.npz")?;
    let e = f.get(&format!("E0{z}"))?.f64();
    let r = f.get(&format!("rng{z}"))?.f64();
    let mut idx: Vec<usize> = (0..e.len()).collect();
    idx.sort_by(|&a, &b| e[a].total_cmp(&e[b]));
    let es: Vec<f64> = idx.iter().map(|&i| e[i]).collect();
    let rs: Vec<f64> = idx.iter().map(|&i| r[i]).collect();
    let v = QuadSpline::new(&es, &rs).eval(e0);
    if v.is_nan() {
        return Err(Error::input(format!(
            "kvp {e0} outside the electron range table"
        )));
    }
    Ok(v)
}

struct Geometry {
    varphi: f64,
    vartheta: f64,
    inv_sin: f64,
    inv_cos: f64,
}

impl Geometry {
    fn new(inp: &Input) -> Self {
        let bet = math::atan(inp.y / inp.z);
        let alp = math::atan(inp.x / inp.z);
        let varphi = math::deg2rad(inp.th) + alp;
        let vartheta = bet;
        Self {
            varphi,
            vartheta,
            inv_sin: math::pow(math::sin(varphi.abs()), -1.0),
            inv_cos: math::pow(math::cos(vartheta), -1.0),
        }
    }

    fn escape(&self, mu_x: f64) -> f64 {
        math::exp(-mu_x * self.inv_sin * self.inv_cos)
    }
}

struct Penetration {
    x: Vec<f64>,
    ne: Vec<f64>,
    pomega: Option<Vec<f64>>,
}

struct Directions {
    theta_e: Vec<f64>,
    domega_e: f64,
    theta: Vec<f64>,
}

fn directions(g: &Geometry) -> Directions {
    let golden_angle = 360.0 * (1.0 - 1.0 / ((1.0 + math::sqrt(5.0)) / 2.0));
    let n = N_THETA_E;
    let mut theta_e = Vec::with_capacity(n + 1);
    let mut theta = Vec::with_capacity(n + 1);
    let ox = [
        math::sin(-g.varphi) * math::cos(g.vartheta),
        math::sin(g.vartheta),
        math::cos(g.vartheta) * math::cos(-g.varphi),
    ];
    for i in 0..=n {
        let s = i as f64;
        let te = math::degrees(math::acos(1.0 - 2.0 * s / n as f64));
        let pe = s * golden_angle;
        let (tr, pr) = (math::deg2rad(te), math::deg2rad(pe));
        let oe = [
            math::cos(tr),
            math::sin(tr) * math::sin(pr),
            -math::sin(tr) * math::cos(pr),
        ];
        let dot = (oe[0] * ox[0] + oe[1] * ox[1]) + oe[2] * ox[2];
        theta_e.push(te);
        theta.push(math::degrees(math::acos(dot)));
    }
    let domega_e = 360.0 * (2.0 * 180.0 / PI) / (n + 1) as f64;
    Directions {
        theta_e,
        domega_e,
        theta,
    }
}

fn parallel_rows<F>(out: &mut [f64], width: usize, f: F)
where
    F: Fn(usize, &mut [f64]) + Sync,
{
    let rows = out.len() / width;
    let workers = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
        .min(rows.max(1));
    let per = rows.div_ceil(workers.max(1));
    std::thread::scope(|scope| {
        for (c, chunk) in out.chunks_mut(per * width).enumerate() {
            let f = &f;
            scope.spawn(move || {
                for (r, row) in chunk.chunks_mut(width).enumerate() {
                    f(c * per + r, row);
                }
            });
        }
    });
}

fn trapz_axis0(v: &[f64], x: &[f64], rows: usize, cols: usize) -> Vec<f64> {
    numeric::trapz_rows(v, rows, cols, x)
}

fn penetration(
    data: &DataDir,
    inp: &Input,
    csda: f64,
    e: &[f64],
    dirs: &Directions,
    need_pomega: bool,
) -> Result<Penetration> {
    let zlist = [29u32, 42, 45, 74];
    let zt = inp.target.z() as i64;
    let mut zd = zlist[0];
    for &zz in &zlist {
        if (zz as i64 - zt).abs() < (zd as i64 - zt).abs() {
            zd = zz;
        }
    }
    let e0 = inp.kvp;
    let sim = data
        .advanced(&format!("Z{zd}_E0sim.npz"))?
        .get("E0_sim")?
        .f64();
    let file_nr = 1 + sim[1..].iter().filter(|&&v| v / e0 <= 1.0).count();
    let file_nr = file_nr.min(sim.len() - 1).max(1);
    let f = data.advanced(&format!("Z{zd}_{file_nr}.npz"))?;
    let x_data = f.get("x")?.f64();
    let u_data = f.get("u")?.f64();
    let e0_data = f.get("E0_table")?.f64();
    let ne_arr = f.get("NE")?;
    let (nu, nx, ne0) = (ne_arr.shape[0], ne_arr.shape[1], ne_arr.shape[2]);
    let mut ne_data = ne_arr.f64();
    let theta_data = f.get("theta_e")?.f64();
    let pom_arr = if need_pomega || inp.diffuse {
        Some(f.get("pomega_e")?)
    } else {
        None
    };
    let pom_data = pom_arr.as_ref().map(|a| a.f64());

    if inp.diffuse {
        let p = pom_data.as_ref().expect("pomega");
        let nt = theta_data.len();
        let plane = nu * nx * ne0;
        let s: Vec<f64> = theta_data
            .iter()
            .map(|&t| math::sin(math::deg2rad(t)).abs())
            .collect();
        let c: Vec<f64> = theta_data
            .iter()
            .map(|&t| math::cos(math::deg2rad(t)).abs())
            .collect();
        for q in 0..plane {
            let mut num = 0.0;
            let mut den = 0.0;
            for t in 0..nt {
                let pv = p[t * plane + q];
                let a = pv * s[t];
                let b = pv * c[t] * s[t];
                if t == 0 {
                    num = a;
                    den = b;
                } else {
                    num += a;
                    den += b;
                }
            }
            let diversion = if den > 0.0 { num / den } else { 2.0 };
            ne_data[q] = ne_data[q] * 2.0 / diversion;
        }
    }

    let inner = trapz_axis0(&ne_data, &u_data, nu, nx * ne0);
    let outer = trapz_axis0(&inner, &x_data, nx, ne0);
    let integrated: Vec<f64> = outer.iter().zip(&e0_data).map(|(a, b)| a * b).collect();
    let weight = 1.0 - (e0 - e0_data[0]) / (e0_data[1] - e0_data[0]);
    let expected = weight * integrated[0] + (1.0 - weight) * integrated[1];

    let u_rel: Vec<f64> = e.iter().map(|&v| v / e0).collect();
    let imap: Vec<f64> = u_rel
        .iter()
        .map(|&u| math::round3((u - u_data[0]) / (u_data[1] - u_data[0])))
        .collect();
    let kmap = math::round3((e0 - e0_data[0]) / (e0_data[1] - e0_data[0]));
    let shape3 = [nu, nx, ne0];
    let grid = Grid {
        data: &ne_data,
        shape: &shape3,
    };
    let n_e = e.len();
    let mut ne = vec![0.0; n_e * nx];
    for i in 0..n_e {
        for j in 0..nx {
            ne[i * nx + j] = grid.linear(&[imap[i], j as f64, kmap], 0.0);
        }
    }
    let inner = trapz_axis0(&ne, &u_rel, n_e, nx);
    let actual = numeric::trapz(&inner, &x_data) * e0;
    for v in ne.iter_mut() {
        *v = *v * expected / actual;
    }

    let pomega = if need_pomega && !inp.diffuse {
        let p = pom_data.as_ref().expect("pomega");
        let pa = pom_arr.as_ref().expect("pomega");
        let shape4 = [pa.shape[0], pa.shape[1], pa.shape[2], pa.shape[3]];
        let g4 = Grid {
            data: p,
            shape: &shape4,
        };
        let nt = dirs.theta_e.len();
        let tmap: Vec<f64> = dirs
            .theta_e
            .iter()
            .map(|&t| math::round3((t - theta_data[0]) / (theta_data[1] - theta_data[0])))
            .collect();
        let ti: Vec<Tap> = tmap.iter().map(|&c| g4.tap(0, c)).collect();
        let ui: Vec<Tap> = imap.iter().map(|&c| g4.tap(1, c)).collect();
        let xi: Vec<Tap> = (0..nx).map(|j| g4.tap(2, j as f64)).collect();
        let ei = g4.tap(3, kmap);
        let mut out = vec![0.0; nt * n_e * nx];
        parallel_rows(&mut out, n_e * nx, |t, row| {
            for i in 0..n_e {
                for j in 0..nx {
                    row[i * nx + j] = g4.eval(&[ti[t], ui[i], xi[j], ei], RESOLUTION);
                }
            }
        });
        let plane = n_e * nx;
        let mut norm = out[..plane].to_vec();
        for t in 1..nt {
            for q in 0..plane {
                norm[q] += out[t * plane + q];
            }
        }
        for t in 0..nt {
            for q in 0..plane {
                out[t * plane + q] /= norm[q] * dirs.domega_e;
            }
        }
        Some(out)
    } else {
        None
    };

    Ok(Penetration {
        x: x_data.iter().map(|&v| v * csda).collect(),
        ne,
        pomega,
    })
}

struct CrossSection {
    sig: Vec<f64>,
    tip: Vec<f64>,
}

fn cross_sections(data: &DataDir, inp: &Input, e: &[f64]) -> Result<CrossSection> {
    let k = inp.k;
    let (n_e, n_k) = (e.len(), k.len());
    let zf = inp.target.z() as f64;
    let mut sig = vec![0.0; n_e * n_k];
    let mut tip = vec![0.0; n_k];
    match inp.brsrc {
        BremSource::Nist => {
            let f = data.advanced("NIST.npz")?;
            let rgi = Rgi2 {
                g0: f.get("E")?.f64().iter().map(|&v| math::ln(v)).collect(),
                g1: f.get("u")?.f64(),
                v: f.get(&format!("chi{}", inp.target.z()))?.f64(),
            };
            let factor = |en: f64, kk: f64, chi: f64| {
                let e_in = (en + ME) / ME;
                let p_in = math::sqrt(e_in * e_in - 1.0);
                let r = zf / (p_in / e_in);
                ((r * r) / kk) * chi * 1e-27
            };
            for i in 0..n_e {
                let le = math::ln(e[i]);
                for j in 0..n_k {
                    let chi = rgi.eval(le, k[j] / e[i], 0.0);
                    sig[i * n_k + j] = factor(e[i], k[j], chi);
                }
            }
            for j in 0..n_k {
                tip[j] = factor(k[j], k[j], rgi.eval(math::ln(k[j]), 1.0, 0.0));
            }
        }
        BremSource::BremsLib => {
            let o = inp.open.ok_or_else(|| {
                Error::input("the BremsLib cross-section needs open data (Params::open)")
            })?;
            let table = o.brem(inp.target.z())?;
            let z = inp.target.z();
            for i in 0..n_e {
                for j in 0..n_k {
                    sig[i * n_k + j] = table.dsigma_dk(z, e[i], k[j]);
                }
            }
            for j in 0..n_k {
                tip[j] = table.dsigma_dk(z, k[j], k[j]);
            }
        }
        BremSource::Classical => {
            let hbar = 6.626e-34 / (2.0 * PI * 1.602e-16);
            let c =
                (16e0 * PI * ME * math::pow(RE, 3.0)) / (3.0 * math::sqrt(3.0) * hbar * C_LIGHT);
            let z2 = (inp.target.z() * inp.target.z()) as f64;
            let betasq = |en: f64| 1.0 - math::pow((en + ME) / ME, -2.0);
            for i in 0..n_e {
                let b = betasq(e[i]);
                for j in 0..n_k {
                    sig[i * n_k + j] = (z2 / (k[j] * b)) * c;
                }
            }
            for j in 0..n_k {
                tip[j] = (z2 / (k[j] * betasq(k[j]))) * c;
            }
        }
    }
    Ok(CrossSection { sig, tip })
}

fn normalized_shape(s: &mut [f64], nt: usize, n_e: usize) {
    let mut col = s[..n_e].to_vec();
    for t in 1..nt {
        for i in 0..n_e {
            col[i] += s[t * n_e + i];
        }
    }
    for t in 0..nt {
        for i in 0..n_e {
            s[t * n_e + i] /= (col[i] / nt as f64) * 4.0 * PI;
        }
    }
}

fn fold(pomega: &[f64], s: &[f64], nt: usize, n_e: usize, nx: usize, domega: f64) -> Vec<f64> {
    let mut out = vec![0.0; n_e * nx];
    for t in 0..nt {
        for i in 0..n_e {
            let sv = s[t * n_e + i];
            for j in 0..nx {
                let v = pomega[(t * n_e + i) * nx + j] * sv;
                if t == 0 {
                    out[i * nx + j] = v;
                } else {
                    out[i * nx + j] += v;
                }
            }
        }
    }
    out.iter_mut().for_each(|v| *v *= domega);
    out
}

struct Kqp {
    s: Vec<f64>,
    shape: [usize; 3],
    theta: Vec<f64>,
    u: Vec<f64>,
    e: Vec<f64>,
}

enum ShapeFn {
    Uniform(f64),
    Shared(Vec<f64>),
    PerEnergy(Kqp),
    PartialWave(Arc<AngularTable>),
}

fn shape_function(data: &DataDir, inp: &Input, dirs: &Directions, e: &[f64]) -> Result<ShapeFn> {
    if inp.angular == Angular::PartialWave {
        if inp.shape == Shape::Uni {
            return Err(Error::input(
                "partial-wave angular distributions need physics casim, kqp or sim",
            ));
        }
        let o = inp.open.ok_or_else(|| {
            Error::input("partial-wave angular distributions need open data (Params::open)")
        })?;
        return Ok(ShapeFn::PartialWave(o.angular(inp.target.z())?));
    }
    Ok(match inp.shape {
        Shape::Uni => ShapeFn::Uniform(1.0 / (4.0 * PI)),
        Shape::Kqp => {
            let f = data.advanced("KQP.npz")?;
            let s = f.get(&format!("S{}", inp.target.z()))?;
            let shape = [s.shape[0], s.shape[1], s.shape[2]];
            ShapeFn::PerEnergy(Kqp {
                s: s.f64(),
                shape,
                theta: f.get("theta")?.f64(),
                u: f.get("u")?.f64(),
                e: f.get("E")?.f64(),
            })
        }
        Shape::Sim | Shape::Casim => {
            let nt = dirs.theta.len();
            let n_e = e.len();
            let mut s = vec![0.0; nt * n_e];
            for i in 0..n_e {
                let gam = (e[i] + ME) / ME;
                let bet = math::sqrt(1.0 - 1.0 / (gam * gam));
                for t in 0..nt {
                    s[t * n_e + i] =
                        math::pow(1.0 - bet * math::cos(math::deg2rad(dirs.theta[t])), -2.0);
                }
            }
            normalized_shape(&mut s, nt, n_e);
            ShapeFn::Shared(s)
        }
    })
}

fn brems(data: &DataDir, inp: &Input, g: &Geometry) -> Result<Part> {
    let k = inp.k;
    let n_k = k.len();
    let dk = k[1] - k[0];
    let z = inp.target.z();
    let att = Attenuation::load(data, z, true, inp.open)?;
    let csda = csda_range_gcm2(data, z, inp.kvp)? / att.rho;
    let n_at = (att.rho / inp.target.amu()) * 6.0221 * 1e23;
    let e0 = inp.kvp;
    let de = 0.01 * e0;
    let n_e = math::rint((e0 - de) / de) as usize + 1;
    let (e, _) = numeric::linspace(de, e0, n_e);
    let ind_min: Vec<usize> = k
        .iter()
        .map(|&kk| e.iter().position(|&en| !(kk / en > 1.0)).unwrap_or(0))
        .collect();
    let dirs = directions(g);
    let need_pomega = inp.shape != Shape::Uni;
    let pen = penetration(data, inp, csda, &e, &dirs, need_pomega)?;
    let nx = pen.x.len();
    let mut x = pen.x.clone();
    let thick = inp.thick_um.map(|t| t * 1e-4);
    if let Some(th) = thick {
        x.iter_mut().for_each(|v| *v = v.min(th));
    }
    let x_escape = escape_depths(inp, &x, thick);
    let cs = cross_sections(data, inp, &e)?;
    let shape = shape_function(data, inp, &dirs, &e)?;
    let nt = dirs.theta.len();
    let shared = match (&shape, &pen.pomega) {
        (ShapeFn::Shared(s), Some(p)) => Some(fold(p, s, nt, n_e, nx, dirs.domega_e)),
        _ => None,
    };
    let summed = matches!(inp.shape, Shape::Kqp | Shape::Sim);
    let width = 2 * nx + 1;
    let mut rows_out = vec![0.0; n_k * width];
    let uniform = vec![
        if let ShapeFn::Uniform(v) = &shape {
            *v
        } else {
            0.0
        };
        n_e * nx
    ];
    parallel_rows(&mut rows_out, width, |i, row| {
        let sub: Vec<f64> = (0..11)
            .map(|j| att.mac((k[i] - dk * 0.5) + (dk * 0.1) * j as f64))
            .collect();
        let mac_mean = numeric::mean(&sub);
        for j in 0..nx {
            row[nx + j] = mac_mean * att.rho * x_escape[j];
        }
        let per_energy;
        let fom: &[f64] = match &shape {
            ShapeFn::Uniform(_) => &uniform,
            ShapeFn::Shared(_) => shared.as_deref().expect("shape"),
            ShapeFn::PerEnergy(q) => {
                let p = pen.pomega.as_ref().expect("pomega");
                let g3 = Grid {
                    data: &q.s,
                    shape: &q.shape,
                };
                let e_taps: Vec<Tap> = e
                    .iter()
                    .map(|&en| g3.tap(2, math::round3((en - q.e[0]) / (q.e[1] - q.e[0]))))
                    .collect();
                let u_taps: Vec<Tap> = e
                    .iter()
                    .map(|&en| g3.tap(1, math::round3((k[i] / en - q.u[0]) / (q.u[1] - q.u[0]))))
                    .collect();
                let mut sh = vec![0.0; nt * n_e];
                for t in 0..nt {
                    let tt = g3.tap(
                        0,
                        math::round3((dirs.theta[t] - q.theta[0]) / (q.theta[1] - q.theta[0])),
                    );
                    for ie in 0..n_e {
                        sh[t * n_e + ie] = g3.eval(&[tt, u_taps[ie], e_taps[ie]], RESOLUTION);
                    }
                }
                normalized_shape(&mut sh, nt, n_e);
                per_energy = fold(p, &sh, nt, n_e, nx, dirs.domega_e);
                &per_energy
            }
            ShapeFn::PartialWave(table) => {
                let p = pen.pomega.as_ref().expect("pomega");
                let mut sh = vec![0.0; nt * n_e];
                for t in 0..nt {
                    for ie in 0..n_e {
                        sh[t * n_e + ie] = table.eval(dirs.theta[t], k[i] / e[ie], e[ie]);
                    }
                }
                normalized_shape(&mut sh, nt, n_e);
                per_energy = fold(p, &sh, nt, n_e, nx, dirs.domega_e);
                &per_energy
            }
        };
        let hi = ind_min[i];
        let lo = if hi == 0 { n_e - 1 } else { hi - 1 };
        let mut nx_e = vec![0.0; n_e * nx];
        for ie in 0..n_e {
            let sg = cs.sig[ie * n_k + i];
            for j in 0..nx {
                nx_e[ie * nx + j] = n_at * pen.ne[ie * nx + j] * sg * fom[ie * nx + j];
            }
        }
        let main = trapz_axis0(&nx_e[hi * nx..], &e[hi..], n_e - hi, nx);
        for j in 0..nx {
            let ne_tip = numeric::interp_pair(
                e[lo],
                pen.ne[lo * nx + j],
                e[hi],
                pen.ne[hi * nx + j],
                k[i],
                0.0,
            );
            let f_tip =
                numeric::interp_pair(e[lo], fom[lo * nx + j], e[hi], fom[hi * nx + j], k[i], 0.0);
            let tip = n_at * ne_tip * cs.tip[i] * f_tip;
            let edge = (k[i] - e[hi]) * (tip + nx_e[hi * nx + j]) / 2.0;
            row[j] = main[j] - edge;
        }
        if summed {
            let w: Vec<f64> = (0..nx)
                .map(|j| row[j] * g.escape(mac_mean * att.rho * x_escape[j]))
                .collect();
            row[2 * nx] = numeric::trapz(&w, &x);
        }
    });
    let mut brem_kx = vec![0.0; n_k * nx];
    let mut filt = vec![0.0; n_k * nx];
    let mut brem_k = vec![0.0; n_k];
    for i in 0..n_k {
        let row = &rows_out[i * width..(i + 1) * width];
        if !summed {
            brem_kx[i * nx..(i + 1) * nx].copy_from_slice(&row[..nx]);
        }
        filt[i * nx..(i + 1) * nx].copy_from_slice(&row[nx..2 * nx]);
        brem_k[i] = row[2 * nx];
    }
    Ok((brem_k, brem_kx, filt, x))
}

type Part = (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>);

struct Lines {
    edge: f64,
    energy: Vec<f64>,
    prob: Vec<f64>,
}

fn open_lines(o: &OpenData, z: u32) -> Result<(Lines, Option<[Lines; 3]>)> {
    let get = |d: u32| -> Result<Option<Lines>> {
        Ok(o.shell_lines(z, d)?.map(|l| Lines {
            edge: l.edge_kev,
            energy: l.energy_kev,
            prob: l.probability,
        }))
    };
    let k = get(1)?.ok_or_else(|| Error::input(format!("EADL has no K shell for Z = {z}")))?;
    let l = match (get(2)?, get(3)?, get(4)?) {
        (Some(a), Some(b), Some(c)) => Some([a, b, c]),
        _ => None,
    };
    Ok((k, l))
}

fn char_lines(f: &Npz) -> Result<(Lines, Option<[Lines; 3]>)> {
    let pk = f.get("PK")?;
    let kk = Lines {
        edge: f.get("UK")?.scalar(),
        energy: f.get("kK")?.f64(),
        prob: {
            let v = pk.f64();
            let s = numeric::sum(&v);
            v.iter().map(|&p| p / s).collect()
        },
    };
    let keys = [
        "UL1", "UL2", "UL3", "kL1", "kL2", "kL3", "PL1", "PL2", "PL3",
    ];
    if !keys.iter().all(|key| f.has(key)) {
        return Ok((kk, None));
    }
    let shell = |n: usize| -> Result<Lines> {
        let p = f.get(&format!("PL{n}"))?;
        let s = if n == 1 {
            p.sum_native()
        } else {
            numeric::sum(&p.f64())
        };
        Ok(Lines {
            edge: f.get(&format!("UL{n}"))?.scalar(),
            energy: f.get(&format!("kL{n}"))?.f64(),
            prob: p.f64().iter().map(|&v| v / s).collect(),
        })
    };
    Ok((kk, Some([shell(1)?, shell(2)?, shell(3)?])))
}

fn depth_dist(f: &Npz, tag: &str, xs: &[f64], e0: f64) -> Result<Option<Vec<f64>>> {
    let rgi = Rgi2 {
        g0: f.get(&format!("x_{tag}"))?.f64(),
        g1: f.get(&format!("E0_{tag}"))?.f64(),
        v: f.get(tag)?.f64(),
    };
    Ok(Some(
        xs.iter().map(|&x| rgi.eval(x, e0, RESOLUTION)).collect(),
    ))
}

fn characteristic(data: &DataDir, inp: &Input, g: &Geometry) -> Result<Part> {
    let k = inp.k;
    let n_k = k.len();
    let dk = k[1] - k[0];
    let z = inp.target.z();
    let (k_lines, l_lines) = match inp.open {
        Some(o) => open_lines(o, z)?,
        None => char_lines(&data.advanced(&format!("Z{z}ch.npz"))?)?,
    };
    let att = Attenuation::load(data, z, false, inp.open)?;
    let csda = csda_range_gcm2(data, z, inp.kvp)? / att.rho;
    let summed = matches!(inp.shape, Shape::Kqp | Shape::Sim);
    let n = if summed { 1500.0 } else { 50.0 };
    let dx = csda / n;
    let thick = inp.thick_um.map(|t| t * 1e-4);
    let dmax = match thick {
        Some(th) => th.min(20.0 * csda),
        None => 20.0 * csda,
    };
    let x = numeric::arange(0.0, dmax + 0.5 * dx, dx);
    let x_escape = escape_depths(inp, &x, thick);
    let xs: Vec<f64> = x.iter().map(|&v| v / csda).collect();
    let nx = x.len();
    let fl = data.advanced(&format!("FluorescenceZ{z}.npz"))?;
    let has = |keys: &[&str]| keys.iter().all(|key| fl.has(key));
    let k_dist = if has(&["x_K", "E0_K", "K"]) {
        depth_dist(&fl, "K", &xs, inp.kvp)?
    } else {
        None
    };
    let l_ok = has(&[
        "x_L1", "E0_L1", "x_L2", "E0_L2", "x_L3", "E0_L3", "L1", "L2", "L3",
    ]);
    let zeros = vec![0.0; nx];
    let l_dist: Vec<Vec<f64>> = if l_ok {
        vec![
            depth_dist(&fl, "L1", &xs, inp.kvp)?.unwrap_or_default(),
            depth_dist(&fl, "L2", &xs, inp.kvp)?.unwrap_or_default(),
            depth_dist(&fl, "L3", &xs, inp.kvp)?.unwrap_or_default(),
        ]
    } else {
        vec![zeros.clone(), zeros.clone(), zeros.clone()]
    };
    let k_dist = k_dist.unwrap_or_else(|| zeros.clone());

    let mut char_k = vec![0.0; n_k];
    let mut char_kx = vec![0.0; n_k * nx];
    let quarter = 1.0 / (4.0 * PI);
    let mut emit = |lines: &Lines, dist: &[f64]| {
        if !(inp.kvp > lines.edge) {
            return;
        }
        for (li, &kl) in lines.energy.iter().enumerate() {
            let mac = att.mac(kl);
            let attn: Vec<f64> = x_escape
                .iter()
                .map(|&xe| g.escape(mac * att.rho * xe))
                .collect();
            let w: Vec<f64> = (0..nx).map(|j| dist[j] * attn[j]).collect();
            let nl = quarter * numeric::trapz(&w, &xs);
            let ind = math::floor((kl - (k[0] - dk * 0.5)) / dk);
            if ind < 0.0 || ind >= n_k as f64 {
                continue;
            }
            let ind = ind as usize;
            let p = lines.prob[li];
            char_k[ind] += nl * p / dk;
            for j in 0..nx {
                char_kx[ind * nx + j] += quarter * (dist[j] * attn[j] / csda) * p / dk;
            }
        }
    };
    if let Some(l) = &l_lines {
        emit(&l[0], &l_dist[0]);
        emit(&l[1], &l_dist[1]);
        emit(&l[2], &l_dist[2]);
    }
    emit(&k_lines, &k_dist);

    let mut filt = vec![0.0; n_k * nx];
    if !summed {
        for i in 0..n_k {
            let mac = att.mac(k[i]);
            for j in 0..nx {
                let mtx = mac * att.rho * x_escape[j];
                filt[i * nx + j] = mtx;
                let a = g.escape(mtx);
                let q = i * nx + j;
                char_kx[q] = if a > RESOLUTION { char_kx[q] / a } else { 0.0 };
            }
        }
    }
    Ok((char_k, char_kx, filt, x))
}

fn surface(data: &DataDir, inp: &Input, g: &Geometry) -> Result<Surface> {
    let z = inp.target.z();
    let k = inp.k;
    let dk = k[1] - k[0];
    let with_ra = Attenuation::load(data, z, true, inp.open)?;
    let without_ra = Attenuation::load(data, z, false, inp.open)?;
    let mu_brem = k
        .iter()
        .map(|&kk| {
            let sub: Vec<f64> = (0..11)
                .map(|j| with_ra.mac((kk - dk * 0.5) + (dk * 0.1) * j as f64))
                .collect();
            numeric::mean(&sub) * with_ra.rho
        })
        .collect();
    let mu_char = k
        .iter()
        .map(|&kk| without_ra.mac(kk) * without_ra.rho)
        .collect();
    Ok(Surface {
        mu_brem,
        mu_char,
        summed_path: g.inv_sin * g.inv_cos,
    })
}

pub fn emission(data: &DataDir, inp: &Input) -> Result<(Emission, Surface)> {
    if inp.k.len() < 2 {
        return Err(Error::input("at least two energy bins are required"));
    }
    let g = Geometry::new(inp);
    let (brem_k, brem_kt, filt, t) = brems(data, inp, &g)?;
    let (char_k, char_kt, filt_char, t_char) = characteristic(data, inp, &g)?;
    let surf = surface(data, inp, &g)?;
    let em = match inp.shape {
        Shape::Kqp | Shape::Sim => Emission::Summed { brem_k, char_k },
        Shape::Uni | Shape::Casim => Emission::Depth {
            brem_kt,
            char_kt,
            t,
            t_char,
            filt,
            filt_char,
        },
    };
    Ok((em, surf))
}
