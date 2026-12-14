use crate::error::{Error, Result};
use crate::zip::{u16_at, u32_at, Archive};
use std::path::Path;

#[derive(Clone, Debug)]
pub enum Values {
    F32(Vec<f32>),
    F64(Vec<f64>),
}

#[derive(Clone, Debug)]
pub struct Array {
    pub shape: Vec<usize>,
    pub values: Values,
}

impl Array {
    pub fn f64(&self) -> Vec<f64> {
        match &self.values {
            Values::F32(v) => v.iter().map(|&x| x as f64).collect(),
            Values::F64(v) => v.clone(),
        }
    }

    pub fn scalar(&self) -> f64 {
        self.f64()[0]
    }

    pub fn sum_native(&self) -> f64 {
        match &self.values {
            Values::F32(v) => crate::numeric::sum_f32(v) as f64,
            Values::F64(v) => crate::numeric::sum(v),
        }
    }
}

pub struct Npz {
    archive: Archive,
}

impl Npz {
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        Ok(Self {
            archive: Archive::open(path)?,
        })
    }

    pub fn has(&self, name: &str) -> bool {
        self.archive.has(&format!("{name}.npy"))
    }

    pub fn get(&self, name: &str) -> Result<Array> {
        let bytes = self.archive.read(&format!("{name}.npy"))?;
        parse_npy(&bytes).map_err(|m| Error::format(self.archive.path(), &format!("{name}: {m}")))
    }
}

fn parse_npy(b: &[u8]) -> std::result::Result<Array, String> {
    if b.len() < 10 || &b[..6] != b"\x93NUMPY" {
        return Err("not an npy array".into());
    }
    let (hlen, start) = if b[6] == 1 {
        (u16_at(b, 8) as usize, 10)
    } else {
        (u32_at(b, 8) as usize, 12)
    };
    let header = std::str::from_utf8(&b[start..start + hlen]).map_err(|_| "bad header")?;
    let descr = field(header, "descr").ok_or("no descr")?;
    let descr = descr.trim_matches(|c| c == '\'' || c == '"');
    let fortran = field(header, "fortran_order")
        .map(|s| s.trim() == "True")
        .unwrap_or(false);
    let shape_txt = header
        .split("'shape':")
        .nth(1)
        .and_then(|s| s.split('(').nth(1))
        .and_then(|s| s.split(')').next())
        .ok_or("no shape")?;
    let shape: Vec<usize> = shape_txt
        .split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<usize>().map_err(|_| "bad shape".to_string()))
        .collect::<std::result::Result<_, _>>()?;
    let count: usize = shape.iter().product();
    let data = &b[start + hlen..];
    let values = match descr {
        "<f4" => Values::F32(
            data.as_chunks::<4>()
                .0
                .iter()
                .take(count)
                .map(|c| f32::from_le_bytes(*c))
                .collect(),
        ),
        "<f8" => Values::F64(
            data.as_chunks::<8>()
                .0
                .iter()
                .take(count)
                .map(|c| f64::from_le_bytes(*c))
                .collect(),
        ),
        d => return Err(format!("dtype {d} unsupported")),
    };
    let values = if fortran && shape.len() > 1 {
        match values {
            Values::F32(v) => Values::F32(to_c_order(&v, &shape)),
            Values::F64(v) => Values::F64(to_c_order(&v, &shape)),
        }
    } else {
        values
    };
    Ok(Array { shape, values })
}

fn to_c_order<T: Copy>(v: &[T], shape: &[usize]) -> Vec<T> {
    let nd = shape.len();
    let mut out = Vec::with_capacity(v.len());
    let mut idx = vec![0usize; nd];
    for _ in 0..v.len() {
        let mut off = 0;
        let mut stride = 1;
        for d in 0..nd {
            off += idx[d] * stride;
            stride *= shape[d];
        }
        out.push(v[off]);
        for d in (0..nd).rev() {
            idx[d] += 1;
            if idx[d] < shape[d] {
                break;
            }
            idx[d] = 0;
        }
    }
    out
}

fn field<'a>(header: &'a str, key: &str) -> Option<&'a str> {
    let pat = format!("'{key}':");
    let rest = header.split(&pat).nth(1)?;
    Some(rest.split(',').next()?.trim())
}
