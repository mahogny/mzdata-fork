//! Agilent ChemStation MSD data files (`DATA.MS`, `dataSim.ms`, `MSD1.MS`).
//!
//! All values are big endian. A 754 byte or 5768 byte header holds Pascal
//! strings (a length byte, then the text) and a few counters; the scan
//! records follow back to back:
//!
//! | words | content |
//! |---|---|
//! | 1 | record length in 16 bit words |
//! | 2 | retention time, ms |
//! | 1 | $2n + 6$ |
//! | 1 | flags: low byte 1 = scan, 3 = SIM; high byte = LC/MSD signal number |
//! | 1 | 0 |
//! | 1 | $n$, the number of points |
//! | 2 | base peak: m/z, abundance (encoded as the points) |
//! | $2n$ | points, m/z descending: $20 \cdot$ m/z, abundance |
//! | 3 | unknown (always 5, 4, 0 in the files studied) |
//! | 2 | total ion current of the uncompressed abundances |
//!
//! An abundance word is a 14 bit mantissa and a 2 bit exponent:
//! $(w \mathbin{\&} 3fff_{16}) \cdot 8^{w \gg 14}$.
use std::fs;
use std::io;
use std::path::{Path, PathBuf};

pub(crate) fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

const GC_TYPE: &str = "GC / MS Data File";
const LC_TYPE: &str = "MSD Spectral File";
/// Where records start when the header does not say.
const DEFAULT_DATA_START: usize = 754;
const RECORD_OVERHEAD: usize = 18 + 10;

/// The instrument family a file comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MsKind {
    /// GC/MSD (`GC / MS Data File`, or an old file without a type string)
    Gc,
    /// LC/MSD (`MSD Spectral File`)
    Lc,
}

/// A scan record's position and summary.
#[derive(Debug, Clone, Copy)]
pub struct MsRecord {
    pub offset: usize,
    pub time_ms: u32,
    pub flags: u16,
    pub point_count: usize,
    /// The total ion current the instrument recorded.
    pub tic: u32,
}

impl MsRecord {
    /// Selected ion monitoring rather than a scan.
    pub fn is_sim(&self) -> bool {
        self.flags & 0xff == 3
    }

    /// The LC/MSD signal (1 for MSD1 and so on); 0 for GC/MSD.
    pub fn signal(&self) -> u8 {
        (self.flags >> 8) as u8
    }
}

/// One ChemStation MSD data file, read into memory.
#[derive(Debug, Clone)]
pub struct MsFile {
    pub path: PathBuf,
    pub kind: MsKind,
    pub sample_name: String,
    pub misc_info: String,
    pub operator: String,
    pub date: String,
    pub instrument: String,
    pub method: String,
    /// LC/MSD only, e.g. `MSD1, Initial Scan Range=100.0-1000.0`.
    pub signal_description: String,
    pub records: Vec<MsRecord>,
    data: Vec<u8>,
}

fn be16(b: &[u8], o: usize) -> Option<u16> {
    b.get(o..o + 2).map(|s| u16::from_be_bytes([s[0], s[1]]))
}

fn be32(b: &[u8], o: usize) -> Option<u32> {
    b.get(o..o + 4).map(|s| u32::from_be_bytes([s[0], s[1], s[2], s[3]]))
}

fn pascal(b: &[u8], o: usize) -> String {
    let Some(&n) = b.get(o) else { return String::new() };
    b.get(o + 1..o + 1 + n as usize)
        .map(|s| s.iter().map(|c| *c as char).collect::<String>().trim().to_string())
        .unwrap_or_default()
}

/// Decode an abundance word.
pub fn abundance(w: u16) -> u32 {
    (w as u32 & 0x3fff) << (3 * (w >> 14) as u32)
}

/// The kind of file the first bytes belong to, if any.
pub fn sniff(head: &[u8]) -> Option<MsKind> {
    let t = pascal(head, 4);
    if t.eq_ignore_ascii_case(GC_TYPE) {
        Some(MsKind::Gc)
    } else if t.eq_ignore_ascii_case(LC_TYPE) {
        Some(MsKind::Lc)
    } else if head.len() > 5 && head[0] == 0x01 && head[1] == 0x32 && head[4] == 0 {
        // early GC/MSD files carry no type string
        Some(MsKind::Gc)
    } else {
        None
    }
}

impl MsFile {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let path = path.as_ref().to_path_buf();
        let data = fs::read(&path)?;
        let kind = sniff(&data).ok_or_else(|| invalid(format!("{}: not a ChemStation MS data file", path.display())))?;
        let start_word = be16(&data, 0x10a).unwrap_or(0) as usize;
        let start = if start_word > 0 { 2 * (start_word - 1) } else { DEFAULT_DATA_START };
        let declared = be16(&data, 0x118).unwrap_or(0) as usize;
        let mut records = Vec::with_capacity(declared);
        let mut p = start;
        while (declared == 0 || records.len() < declared) && p + RECORD_OVERHEAD <= data.len() {
            let size = 2 * be16(&data, p).unwrap() as usize;
            let n = be16(&data, p + 12).unwrap() as usize;
            if size != RECORD_OVERHEAD + 4 * n || p + size > data.len() || be16(&data, p + 6) != Some((2 * n + 6) as u16) {
                if declared > 0 {
                    return Err(invalid(format!(
                        "{}: scan record {} at byte {p} is not understood",
                        path.display(),
                        records.len() + 1
                    )));
                }
                // without a scan count, the records end where the data stop
                // looking like records
                break;
            }
            records.push(MsRecord {
                offset: p,
                time_ms: be32(&data, p + 2).unwrap(),
                flags: be16(&data, p + 8).unwrap(),
                point_count: n,
                tic: be32(&data, p + size - 4).unwrap(),
            });
            p += size;
        }
        if declared > 0 && records.len() < declared {
            log::warn!("{}: {} of {declared} scan records present", path.display(), records.len());
        }
        let signal_description = if kind == MsKind::Lc { pascal(&data, 0x140) } else { String::new() };
        Ok(Self {
            kind,
            sample_name: pascal(&data, 0x18),
            misc_info: pascal(&data, 0x56),
            operator: pascal(&data, 0x94),
            date: pascal(&data, 0xb2),
            instrument: pascal(&data, 0xd0),
            method: pascal(&data, 0xe4),
            signal_description,
            records,
            path,
            data,
        })
    }

    pub fn len(&self) -> usize {
        self.records.len()
    }

    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    /// The points of a record as m/z (ascending) and abundance.
    pub fn read_scan(&self, index: usize) -> io::Result<(Vec<f64>, Vec<f32>)> {
        let r = self.records.get(index).ok_or_else(|| invalid("scan index out of range"))?;
        let mut mz = Vec::with_capacity(r.point_count);
        let mut ab = Vec::with_capacity(r.point_count);
        for k in (0..r.point_count).rev() {
            let o = r.offset + 18 + 4 * k;
            mz.push(be16(&self.data, o).unwrap() as f64 / 20.0);
            ab.push(abundance(be16(&self.data, o + 2).unwrap()) as f32);
        }
        Ok((mz, ab))
    }
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn test_abundance() {
        assert_eq!(abundance(0x4922), 18704);
        assert_eq!(abundance(0x0438), 1080);
        assert_eq!(abundance(0xc001), 512);
    }

    fn record(time: u32, flags: u16, points: &[(u16, u16)], tic: u32) -> Vec<u8> {
        let n = points.len();
        let mut w: Vec<u16> = vec![(14 + 2 * n) as u16];
        w.extend([(time >> 16) as u16, time as u16, (2 * n + 6) as u16, flags, 0, n as u16]);
        w.extend([points[0].0, points[0].1]);
        for (m, a) in points {
            w.extend([*m, *a]);
        }
        w.extend([5, 4, 0, (tic >> 16) as u16, tic as u16]);
        w.iter().flat_map(|v| v.to_be_bytes()).collect()
    }

    #[test]
    fn test_walk_without_header_counts() {
        let mut data = vec![0u8; DEFAULT_DATA_START];
        data[4] = LC_TYPE.len() as u8;
        data[5..5 + LC_TYPE.len()].copy_from_slice(LC_TYPE.as_bytes());
        data.extend(record(1500, 0x0103, &[(4086, 207)], 207));
        data.extend(record(2100, 0x0101, &[(2100, 0x4922), (2020, 0x0438)], 19784));
        let dir = std::env::temp_dir().join(format!("mzdata-chemstation-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let path = dir.join("MSD1.MS");
        fs::write(&path, &data).unwrap();
        let f = MsFile::open(&path).unwrap();
        fs::remove_dir_all(&dir).ok();
        assert_eq!(f.kind, MsKind::Lc);
        assert_eq!(f.len(), 2);
        assert!(f.records[0].is_sim() && f.records[0].signal() == 1);
        let (mz, ab) = f.read_scan(1).unwrap();
        assert_eq!(mz, vec![101.0, 105.0]);
        assert_eq!(ab, vec![1080.0, 18704.0]);
        assert_eq!(f.records[1].tic, 19784);
    }
}
