use crate::error::{Error, Result};
use crate::math;
use std::collections::HashMap;
use std::path::{Path, PathBuf};

#[derive(Clone, Debug)]
pub struct Tab1 {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    breaks: Vec<usize>,
    laws: Vec<u32>,
}

impl Tab1 {
    pub fn eval(&self, v: f64) -> f64 {
        let n = self.x.len();
        if n == 0 || !(v >= self.x[0]) || v > self.x[n - 1] {
            return 0.0;
        }
        let i = (self.x.partition_point(|&a| a <= v) - 1).min(n - 2);
        let (x0, x1, y0, y1) = (self.x[i], self.x[i + 1], self.y[i], self.y[i + 1]);
        if x1 == x0 {
            return y1;
        }
        let r = self
            .breaks
            .iter()
            .position(|&b| i + 1 < b)
            .unwrap_or(self.breaks.len() - 1);
        match self.laws[r] {
            1 => y0,
            3 => y0 + (y1 - y0) * (math::ln(v) - math::ln(x0)) / (math::ln(x1) - math::ln(x0)),
            4 if y0 > 0.0 && y1 > 0.0 => {
                math::exp(math::ln(y0) + (math::ln(y1) - math::ln(y0)) * (v - x0) / (x1 - x0))
            }
            5 if y0 > 0.0 && y1 > 0.0 => math::exp(
                math::ln(y0)
                    + (math::ln(y1) - math::ln(y0)) * (math::ln(v) - math::ln(x0))
                        / (math::ln(x1) - math::ln(x0)),
            ),
            _ => y0 + (y1 - y0) * (v - x0) / (x1 - x0),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Transition {
    pub to: u32,
    pub second: u32,
    pub energy_ev: f64,
    pub probability: f64,
}

#[derive(Clone, Debug)]
pub struct Subshell {
    pub id: u32,
    pub binding_ev: f64,
    pub electrons: f64,
    pub transitions: Vec<Transition>,
}

enum Product {
    Loss(Tab1),
    Mean(Vec<f64>, Vec<f64>),
}

fn spectrum_mean(pts: &[(f64, f64)], lep: u32) -> Option<f64> {
    let mut norm = 0.0;
    let mut first = 0.0;
    for w in pts.windows(2) {
        let ((e0, b0), (e1, b1)) = (w[0], w[1]);
        let h = e1 - e0;
        match lep {
            1 => {
                norm += h * b0;
                first += h * b0 * (e0 + e1) / 2.0;
            }
            2 => {
                norm += h * (b0 + b1) / 2.0;
                first += h * ((e0 * b0 + e1 * b1) / 3.0 + (e0 * b1 + e1 * b0) / 6.0);
            }
            _ => return None,
        }
    }
    Some(if norm > 0.0 { first / norm } else { 0.0 })
}

pub struct Endf {
    path: PathBuf,
    text: String,
    materials: HashMap<u32, (usize, usize)>,
}

fn field(line: &str, i: usize) -> &str {
    let s = (i * 11).min(line.len());
    let e = ((i + 1) * 11).min(line.len());
    &line[s..e]
}

fn number(s: &str) -> f64 {
    let t = s.trim();
    if t.is_empty() {
        return 0.0;
    }
    if let Ok(v) = t.parse::<f64>() {
        return v;
    }
    let b = t.as_bytes();
    for i in (1..b.len()).rev() {
        if (b[i] == b'+' || b[i] == b'-') && b[i - 1] != b'e' && b[i - 1] != b'E' {
            if let Ok(v) = format!("{}e{}", &t[..i], &t[i..]).parse::<f64>() {
                return v;
            }
        }
    }
    f64::NAN
}

fn ids(line: &str) -> (u32, u32, u32) {
    let tail = if line.len() >= 75 { &line[66..75] } else { "" };
    let mat = tail
        .get(0..4)
        .and_then(|s| s.trim().parse().ok())
        .unwrap_or(0);
    let mf = tail
        .get(4..6)
        .and_then(|s| s.trim().parse().ok())
        .unwrap_or(0);
    let mt = tail
        .get(6..9)
        .and_then(|s| s.trim().parse().ok())
        .unwrap_or(0);
    (mat, mf, mt)
}

struct Reader<'a> {
    lines: Vec<&'a str>,
    pos: usize,
}

impl<'a> Reader<'a> {
    fn line(&mut self) -> Option<&'a str> {
        let l = self.lines.get(self.pos).copied();
        self.pos += 1;
        l
    }

    fn values(&mut self, n: usize) -> Option<Vec<f64>> {
        let mut out = Vec::with_capacity(n);
        while out.len() < n {
            let l = self.line()?;
            for i in 0..6 {
                if out.len() < n {
                    out.push(number(field(l, i)));
                }
            }
        }
        Some(out)
    }

    fn cont(&mut self) -> Option<[f64; 6]> {
        let l = self.line()?;
        Some([0, 1, 2, 3, 4, 5].map(|i| number(field(l, i))))
    }

    fn tab1(&mut self) -> Option<(f64, f64, Tab1)> {
        self.tab1_head().map(|(c, t)| (c[0], c[1], t))
    }

    fn tab1_head(&mut self) -> Option<([f64; 6], Tab1)> {
        let c = self.cont()?;
        let (nr, np) = (c[4] as usize, c[5] as usize);
        let interp = self.values(2 * nr)?;
        let pts = self.values(2 * np)?;
        Some((
            c,
            Tab1 {
                x: pts.iter().step_by(2).copied().collect(),
                y: pts.iter().skip(1).step_by(2).copied().collect(),
                breaks: interp.iter().step_by(2).map(|&v| v as usize).collect(),
                laws: interp
                    .iter()
                    .skip(1)
                    .step_by(2)
                    .map(|&v| v as u32)
                    .collect(),
            },
        ))
    }
}

impl Endf {
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let text = std::fs::read_to_string(&path).map_err(|e| Error::io(&path, e))?;
        let mut materials: HashMap<u32, (usize, usize)> = HashMap::new();
        let mut offset = 0;
        for line in text.split_inclusive('\n') {
            let (mat, _, _) = ids(line.trim_end_matches(['\r', '\n']));
            if mat > 0 {
                let e = materials.entry(mat).or_insert((offset, offset));
                e.1 = offset + line.len();
            }
            offset += line.len();
        }
        Ok(Self {
            path,
            text,
            materials,
        })
    }

    fn section(&self, z: u32, mf: u32, mt: u32) -> Option<Reader<'_>> {
        let (s, e) = *self.materials.get(&(z * 100))?;
        let lines: Vec<&str> = self.text[s..e]
            .lines()
            .map(|l| l.trim_end_matches('\r'))
            .filter(|l| {
                let (_, f, t) = ids(l);
                f == mf && t == mt
            })
            .collect();
        if lines.is_empty() {
            None
        } else {
            Some(Reader { lines, pos: 0 })
        }
    }

    fn missing(&self, what: &str) -> Error {
        Error::format(&self.path, what)
    }

    pub fn awr(&self, z: u32) -> Result<f64> {
        let mut r = self
            .section(z, 1, 451)
            .ok_or_else(|| self.missing(&format!("Z = {z} not present")))?;
        Ok(r.cont().ok_or_else(|| self.missing("bad header"))?[1])
    }

    pub fn tab(&self, z: u32, mf: u32, mt: u32) -> Result<Option<Tab1>> {
        let Some(mut r) = self.section(z, mf, mt) else {
            return Ok(None);
        };
        r.cont();
        r.tab1()
            .map(|(_, _, t)| Some(t))
            .ok_or_else(|| self.missing(&format!("Z = {z} MF {mf} MT {mt}: truncated")))
    }

    pub fn energy_loss(&self, z: u32, mt: u32) -> Result<Option<Tab1>> {
        Ok(self.products(z, mt)?.into_iter().find_map(|p| match p {
            (11, Product::Loss(t)) => Some(t),
            _ => None,
        }))
    }

    pub fn mean_secondary(&self, z: u32, mt: u32) -> Result<Option<(Vec<f64>, Vec<f64>)>> {
        Ok(self.products(z, mt)?.into_iter().find_map(|p| match p {
            (11, Product::Mean(e, m)) => Some((e, m)),
            _ => None,
        }))
    }

    fn products(&self, z: u32, mt: u32) -> Result<Vec<(u32, Product)>> {
        let Some(mut r) = self.section(z, 26, mt) else {
            return Ok(Vec::new());
        };
        let bad = || self.missing(&format!("Z = {z} MF 26 MT {mt}: truncated"));
        let head = r.cont().ok_or_else(bad)?;
        let mut out = Vec::new();
        for _ in 0..head[4] as usize {
            let (c, _) = r.tab1_head().ok_or_else(bad)?;
            let (zap, law) = (c[0] as u32, c[3] as u32);
            match law {
                8 => {
                    let (_, _, t) = r.tab1().ok_or_else(bad)?;
                    out.push((zap, Product::Loss(t)));
                }
                1 => {
                    let c = r.cont().ok_or_else(bad)?;
                    let (lep, nr, ne) = (c[3] as u32, c[4] as usize, c[5] as usize);
                    r.values(2 * nr).ok_or_else(bad)?;
                    let mut e = Vec::with_capacity(ne);
                    let mut m = Vec::with_capacity(ne);
                    for _ in 0..ne {
                        let l = r.cont().ok_or_else(bad)?;
                        let (nw, na) = (l[4] as usize, l[3] as usize);
                        let v = r.values(nw).ok_or_else(bad)?;
                        let step = na + 2;
                        let pts: Vec<(f64, f64)> =
                            v.chunks_exact(step).map(|q| (q[0], q[1])).collect();
                        e.push(l[1]);
                        m.push(spectrum_mean(&pts, lep).ok_or_else(|| {
                            self.missing(&format!(
                                "Z = {z} MF 26 MT {mt}: unsupported secondary-energy law {lep}"
                            ))
                        })?);
                    }
                    out.push((zap, Product::Mean(e, m)));
                }
                _ => {
                    return Err(
                        self.missing(&format!("Z = {z} MF 26 MT {mt}: unsupported law {law}"))
                    )
                }
            }
        }
        Ok(out)
    }

    pub fn subshells(&self, z: u32) -> Result<Vec<Subshell>> {
        let mut r = self
            .section(z, 28, 533)
            .ok_or_else(|| self.missing(&format!("Z = {z}: no relaxation data")))?;
        let head = r.cont().ok_or_else(|| self.missing("bad MF28 header"))?;
        let nss = head[4] as usize;
        let mut out = Vec::with_capacity(nss);
        for _ in 0..nss {
            let c = r.cont().ok_or_else(|| self.missing("truncated MF28"))?;
            let ntr = c[5] as usize;
            let v = r
                .values(6 * (ntr + 1))
                .ok_or_else(|| self.missing("truncated MF28 list"))?;
            out.push(Subshell {
                id: c[0] as u32,
                binding_ev: v[0],
                electrons: v[1],
                transitions: (0..ntr)
                    .map(|t| {
                        let q = &v[6 * (t + 1)..6 * (t + 2)];
                        Transition {
                            to: q[0] as u32,
                            second: q[1] as u32,
                            energy_ev: q[2],
                            probability: q[3],
                        }
                    })
                    .collect(),
            });
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_endf_numbers() {
        assert_eq!(number(" 1.00000000"), 1.0);
        assert_eq!(number("2.14150E-4"), 2.1415e-4);
        assert_eq!(number(" 1.000000+3"), 1000.0);
        assert_eq!(number("-2.5000-02"), -0.025);
        assert_eq!(number(".999242000"), 0.999242);
        assert_eq!(number("           "), 0.0);
    }

    #[test]
    fn lin_lin_with_edge() {
        let t = Tab1 {
            x: vec![1.0, 2.0, 2.0, 4.0],
            y: vec![1.0, 2.0, 10.0, 6.0],
            breaks: vec![4],
            laws: vec![2],
        };
        assert_eq!(t.eval(1.5), 1.5);
        assert_eq!(t.eval(2.0), 10.0);
        assert_eq!(t.eval(3.0), 8.0);
        assert_eq!(t.eval(5.0), 0.0);
    }
}
