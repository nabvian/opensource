use crate::error::{Error, Result};
use std::collections::HashMap;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

struct Entry {
    method: u16,
    compressed: u64,
    uncompressed: u64,
    offset: u64,
}

pub struct Archive {
    path: PathBuf,
    entries: HashMap<String, Entry>,
}

pub(crate) fn u16_at(b: &[u8], i: usize) -> u16 {
    u16::from_le_bytes([b[i], b[i + 1]])
}

pub(crate) fn u32_at(b: &[u8], i: usize) -> u32 {
    u32::from_le_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]])
}

fn u64_at(b: &[u8], i: usize) -> u64 {
    let mut a = [0u8; 8];
    a.copy_from_slice(&b[i..i + 8]);
    u64::from_le_bytes(a)
}

fn read_at(f: &mut File, path: &Path, offset: u64, len: usize) -> Result<Vec<u8>> {
    f.seek(SeekFrom::Start(offset))
        .map_err(|e| Error::io(path, e))?;
    let mut buf = vec![0u8; len];
    f.read_exact(&mut buf).map_err(|e| Error::io(path, e))?;
    Ok(buf)
}

impl Archive {
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let mut f = File::open(&path).map_err(|e| Error::io(&path, e))?;
        let size = f.seek(SeekFrom::End(0)).map_err(|e| Error::io(&path, e))?;
        let tail_start = size - size.min(65_557);
        let tail = read_at(&mut f, &path, tail_start, (size - tail_start) as usize)?;
        let eocd = (0..tail.len().saturating_sub(21))
            .rev()
            .find(|&i| u32_at(&tail, i) == 0x0605_4b50)
            .ok_or_else(|| Error::format(&path, "zip end record not found"))?;
        let mut count = u16_at(&tail, eocd + 10) as u64;
        let mut cd_size = u32_at(&tail, eocd + 12) as u64;
        let mut cd_offset = u32_at(&tail, eocd + 16) as u64;
        if eocd >= 20 && u32_at(&tail, eocd - 20) == 0x0706_4b50 {
            let rec_offset = u64_at(&tail, eocd - 12);
            let rec = read_at(&mut f, &path, rec_offset, 56)?;
            if u32_at(&rec, 0) != 0x0606_4b50 {
                return Err(Error::format(&path, "bad zip64 end record"));
            }
            count = u64_at(&rec, 32);
            cd_size = u64_at(&rec, 40);
            cd_offset = u64_at(&rec, 48);
        }
        let cd = read_at(&mut f, &path, cd_offset, cd_size as usize)?;
        let mut entries = HashMap::with_capacity(count as usize);
        let mut p = 0;
        for _ in 0..count {
            if u32_at(&cd, p) != 0x0201_4b50 {
                return Err(Error::format(&path, "bad zip central directory"));
            }
            let method = u16_at(&cd, p + 10);
            let mut compressed = u32_at(&cd, p + 20) as u64;
            let mut uncompressed = u32_at(&cd, p + 24) as u64;
            let name_len = u16_at(&cd, p + 28) as usize;
            let extra_len = u16_at(&cd, p + 30) as usize;
            let comment_len = u16_at(&cd, p + 32) as usize;
            let mut offset = u32_at(&cd, p + 42) as u64;
            let name = String::from_utf8_lossy(&cd[p + 46..p + 46 + name_len]).into_owned();
            let extra = &cd[p + 46 + name_len..p + 46 + name_len + extra_len];
            let mut q = 0;
            while q + 4 <= extra.len() {
                let id = u16_at(extra, q);
                let len = u16_at(extra, q + 2) as usize;
                if id == 1 {
                    let mut r = q + 4;
                    if uncompressed == 0xFFFF_FFFF {
                        uncompressed = u64_at(extra, r);
                        r += 8;
                    }
                    if compressed == 0xFFFF_FFFF {
                        compressed = u64_at(extra, r);
                        r += 8;
                    }
                    if offset == 0xFFFF_FFFF {
                        offset = u64_at(extra, r);
                    }
                }
                q += 4 + len;
            }
            entries.insert(
                name,
                Entry {
                    method,
                    compressed,
                    uncompressed,
                    offset,
                },
            );
            p += 46 + name_len + extra_len + comment_len;
        }
        Ok(Self { path, entries })
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn names(&self) -> impl Iterator<Item = &str> {
        self.entries.keys().map(String::as_str)
    }

    pub fn has(&self, name: &str) -> bool {
        self.entries.contains_key(name)
    }

    pub fn read(&self, name: &str) -> Result<Vec<u8>> {
        let e = self
            .entries
            .get(name)
            .ok_or_else(|| Error::format(&self.path, &format!("missing entry '{name}'")))?;
        let mut f = File::open(&self.path).map_err(|err| Error::io(&self.path, err))?;
        let local = read_at(&mut f, &self.path, e.offset, 30)?;
        let skip = 30 + u16_at(&local, 26) as u64 + u16_at(&local, 28) as u64;
        let raw = read_at(&mut f, &self.path, e.offset + skip, e.compressed as usize)?;
        match e.method {
            0 => Ok(raw),
            8 => miniz_oxide::inflate::decompress_to_vec_with_limit(&raw, e.uncompressed as usize)
                .map_err(|_| Error::format(&self.path, "inflate failed")),
            m => Err(Error::format(
                &self.path,
                &format!("zip method {m} unsupported"),
            )),
        }
    }
}
