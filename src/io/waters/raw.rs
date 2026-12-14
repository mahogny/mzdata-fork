//! The files of a Waters MassLynx `.raw` directory, decoded without the
//! mzdata spectrum model.
//!
//! Layouts (little endian), as far as used here:
//!
//! - `_FUNCTNS.INF`: one 416 byte record per function. Byte 0: function
//!   type in the low 5 bits (the MassLynx function type numbering, e.g. 0
//!   scan, 6 daughters, 9 MRM, 12 diode array, 16 TOF daughter, 18 TOF MS),
//!   bit 5 set for negative ion mode. Byte 1 bit 7 marks the lock mass
//!   reference function. `f32` at 0x18: the precursor (set) mass of
//!   daughter scans. Three arrays of 32 `f32` at 0x20, 0xA0 and 0x120: per
//!   transition dwell, low mass (MRM: Q1) and high mass (MRM: Q3).
//! - `_FUNCnnn.IDX`: one record per scan, 22 bytes (`u32` data offset, `u32`
//!   with the record count in its low 24 bits) or 30 bytes (`u64` data
//!   offset at 0x16); both with the total ion current as `f32` at 0x08, the
//!   retention time in minutes as `f32` at 0x0C and a flag byte at 7. Flag bit 6 (0x40) is set when the stored m/z
//!   values are already calibrated.
//! - `_FUNCnnn.DAT`: the scans' records, 4 bytes (MRM: one intensity per
//!   transition), 6 bytes (`u16` count, byte with m/z exponent $e$ in the
//!   high and intensity exponent $g$ in the low nibble, `u24` m/z mantissa
//!   $M$; m/z $= M \cdot 2^{e-24}$, intensity $= count \cdot 4^g$), or 8
//!   and 12 bytes (an intensity word, then an m/z word with exponent $E$ in
//!   bits 27 to 31 and mantissa $F$ in bits 0 to 26: m/z $= F \cdot
//!   2^{E-27}$; the intensity word has a 21 bit mantissa and a 5 bit
//!   exponent at bit 22: $mant \cdot 2^{exp-21}$).
//! - `_HEADER.TXT`: `$$ Cal Function N: c0,c1,...,T1` gives the calibration
//!   $m/z = (\sum_k c_k \sqrt{m}^k)^2$ for uncalibrated stored values $m$;
//!   with `T0` it is $m/z = \sum_k c_k m^k$.
//! - `_FUNCnnn.STS`: a parameter table of per-scan values ("Collision
//!   Energy", "Set Mass", ...).
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Find `name` in `dir`, ignoring case.
pub(crate) fn find_ci(dir: &Path, name: &str) -> Option<PathBuf> {
    let exact = dir.join(name);
    if exact.exists() {
        return Some(exact);
    }
    std::fs::read_dir(dir)
        .ok()?
        .flatten()
        .find(|e| e.file_name().to_string_lossy().eq_ignore_ascii_case(name))
        .map(|e| e.path())
}

/// MassLynx function types (the low 5 bits of `_FUNCTNS.INF` byte 0).
pub mod function_type {
    pub const SCAN: u8 = 0;
    pub const SIR: u8 = 1;
    pub const PARENTS: u8 = 5;
    pub const DAUGHTERS: u8 = 6;
    pub const NEUTRAL_LOSS: u8 = 7;
    pub const NEUTRAL_GAIN: u8 = 8;
    pub const MRM: u8 = 9;
    pub const Q1F: u8 = 10;
    pub const MS2: u8 = 11;
    pub const DIODE_ARRAY: u8 = 12;
    pub const TOF: u8 = 13;
    pub const TOF_SURVEY: u8 = 15;
    pub const TOF_DAUGHTER: u8 = 16;
    pub const MALDI_TOF: u8 = 17;
    pub const TOF_MS: u8 = 18;
    pub const TOF_PARENT: u8 = 19;
    pub const AUTO_DAUGHTERS: u8 = 24;
}

/// A `_FUNCTNS.INF` record.
#[derive(Debug, Clone)]
pub struct FunctionInfo {
    /// 1-based function number
    pub number: usize,
    pub function_type: u8,
    pub negative: bool,
    pub lock_mass: bool,
    pub set_mass: f32,
    pub dwell: Vec<f32>,
    pub low: Vec<f32>,
    pub high: Vec<f32>,
}

impl FunctionInfo {
    fn parse(number: usize, r: &[u8]) -> Self {
        let f = |o: usize| f32::from_le_bytes(r[o..o + 4].try_into().unwrap());
        let arr = |base: usize| (0..32).map(|k| f(base + 4 * k)).collect::<Vec<_>>();
        Self {
            number,
            function_type: r[0] & 0x1f,
            negative: r[0] & 0x20 != 0,
            lock_mass: r[1] & 0x80 != 0,
            set_mass: f(0x18),
            dwell: arr(0x20),
            low: arr(0xA0),
            high: arr(0x120),
        }
    }

    /// (MS level, kind) of the function's spectra, or `None` for non-MS
    /// functions.
    pub fn ms_kind(&self) -> Option<(u8, SpectrumKind)> {
        use function_type::*;
        Some(match self.function_type {
            DAUGHTERS | MS2 | TOF_DAUGHTER | AUTO_DAUGHTERS => (2, SpectrumKind::MSn),
            SIR => (1, SpectrumKind::Sim),
            MRM => (2, SpectrumKind::Srm),
            NEUTRAL_LOSS => (2, SpectrumKind::NeutralLoss),
            NEUTRAL_GAIN => (2, SpectrumKind::NeutralGain),
            PARENTS | SCAN | Q1F | TOF | TOF_MS | TOF_SURVEY | TOF_PARENT | MALDI_TOF => (1, SpectrumKind::MS1),
            _ => return None,
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpectrumKind {
    MS1,
    MSn,
    Sim,
    Srm,
    NeutralLoss,
    NeutralGain,
}

/// An index entry of a scan.
#[derive(Debug, Clone)]
pub struct ScanEntry {
    pub offset: u64,
    pub end: u64,
    /// Minutes
    pub time: f32,
    /// The total ion current the instrument recorded
    pub tic: f32,
    pub flags: u8,
    /// Record count (22 byte index only)
    pub count: Option<u32>,
}

/// The per-scan statistics table (`_FUNCnnn.STS`).
#[derive(Debug, Clone, Default)]
pub struct ScanStats {
    channels: HashMap<String, (u16, usize)>,
    record_size: usize,
    data: Vec<u8>,
}

impl ScanStats {
    fn parse(b: Vec<u8>) -> io::Result<Self> {
        if b.len() < 32 {
            return Err(invalid("STS file too short"));
        }
        let u16le = |o: usize| u16::from_le_bytes(b[o..o + 2].try_into().unwrap()) as usize;
        let (data_offset, record_size, n_desc) = (u16le(0), u16le(4), u16le(6));
        if data_offset != 32 + 48 * n_desc || data_offset > b.len() {
            return Err(invalid("STS header does not match its descriptors"));
        }
        let mut channels = HashMap::new();
        for k in 0..n_desc {
            let d = &b[32 + 48 * k..32 + 48 * (k + 1)];
            let typ = u16::from_le_bytes(d[2..4].try_into().unwrap());
            let off = u16::from_le_bytes(d[4..6].try_into().unwrap()) as usize;
            let name: Vec<u8> = d[6..].iter().copied().take_while(|c| *c != 0).collect();
            channels.insert(String::from_utf8_lossy(&name).trim().to_string(), (typ, off));
        }
        Ok(Self { channels, record_size, data: b[data_offset..].to_vec() })
    }

    /// The number of records.
    pub fn len(&self) -> usize {
        self.data.len().checked_div(self.record_size).unwrap_or(0)
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The bytes of channel `name` for record `index`, to the record's end.
    pub fn raw(&self, index: usize, name: &str) -> Option<&[u8]> {
        let (_, off) = *self.channels.get(name)?;
        let r = self.data.get(index * self.record_size..(index + 1) * self.record_size)?;
        r.get(off..)
    }

    /// The value of channel `name` for the scan at `index`.
    pub fn get(&self, index: usize, name: &str) -> Option<f64> {
        let (typ, off) = *self.channels.get(name)?;
        let r = self.data.get(index * self.record_size..(index + 1) * self.record_size)?;
        let b = r.get(off..)?;
        Some(match typ {
            0 => *b.first()? as f64,
            1 => i16::from_le_bytes(b.get(..2)?.try_into().ok()?) as f64,
            2 => u32::from_le_bytes(b.get(..4)?.try_into().ok()?) as f64,
            3 => f32::from_le_bytes(b.get(..4)?.try_into().ok()?) as f64,
            _ => return None,
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CalibrationKind {
    /// $m' = \sum_k c_k m^k$
    T0,
    /// $m' = (\sum_k c_k \sqrt{m}^k)^2$
    T1,
}

/// A `$$ Cal Function N` calibration of `_HEADER.TXT`.
#[derive(Debug, Clone)]
pub struct Calibration {
    pub kind: CalibrationKind,
    pub coefficients: Vec<f64>,
}

impl Calibration {
    pub fn apply(&self, m: f64) -> f64 {
        let x = match self.kind {
            CalibrationKind::T0 => m,
            CalibrationKind::T1 => m.sqrt(),
        };
        let mut t = 0.0;
        for (k, ck) in self.coefficients.iter().enumerate() {
            t += ck * x.powf(k as f64);
        }
        match self.kind {
            CalibrationKind::T0 => t,
            CalibrationKind::T1 => t * t,
        }
    }
}

/// One function's index and data file.
pub struct FunctionData {
    pub info: FunctionInfo,
    pub scans: Vec<ScanEntry>,
    pub stats: ScanStats,
    /// Bytes per DAT record
    pub width: usize,
    /// T1 calibration coefficients
    pub calibration: Option<Calibration>,
    /// Per drift bin data is stored separately (`.cdt`, not decoded); the
    /// `.DAT` scans are summed over drift time
    pub ion_mobility: bool,
    dat: Option<File>,
    whole: Option<Vec<u8>>,
}

const IDX_A: usize = 22;
const IDX_B: usize = 30;

fn parse_idx(b: &[u8], dat_size: u64) -> io::Result<Vec<ScanEntry>> {
    let fits_a = |b: &[u8]| -> bool {
        if !b.len().is_multiple_of(IDX_A) {
            return false;
        }
        let mut prev = 0u64;
        for r in b.as_chunks::<IDX_A>().0 {
            let off = u32::from_le_bytes(r[0..4].try_into().unwrap()) as u64;
            if off < prev || off > dat_size {
                return false;
            }
            prev = off;
        }
        true
    };
    let variant = match (b.len().is_multiple_of(IDX_A), b.len().is_multiple_of(IDX_B)) {
        (true, false) => IDX_A,
        (false, true) => IDX_B,
        (true, true) => {
            if fits_a(b) {
                IDX_A
            } else {
                IDX_B
            }
        }
        (false, false) => return Err(invalid(format!("IDX file of {} bytes", b.len()))),
    };
    let mut scans: Vec<ScanEntry> = b
        .chunks_exact(variant)
        .map(|r| {
            let (offset, count) = if variant == IDX_A {
                let w = u32::from_le_bytes(r[4..8].try_into().unwrap());
                (u32::from_le_bytes(r[0..4].try_into().unwrap()) as u64, Some(w & 0x00ff_ffff))
            } else {
                (u64::from_le_bytes(r[0x16..0x1e].try_into().unwrap()), None)
            };
            ScanEntry {
                offset,
                end: 0,
                time: f32::from_le_bytes(r[0x0c..0x10].try_into().unwrap()),
                tic: f32::from_le_bytes(r[0x08..0x0c].try_into().unwrap()),
                flags: r[7],
                count,
            }
        })
        .collect();
    for i in 0..scans.len() {
        scans[i].end = if i + 1 < scans.len() { scans[i + 1].offset } else { dat_size };
        if scans[i].end < scans[i].offset {
            return Err(invalid("IDX data offsets decrease"));
        }
    }
    Ok(scans)
}

/// Whether `buf` reads as `width` byte records with valid, non-decreasing
/// m/z words.
fn mz_words_fit(buf: &[u8], width: usize) -> bool {
    if buf.is_empty() || !buf.len().is_multiple_of(width) {
        return false;
    }
    let mut prev = 0.0;
    for r in buf.chunks_exact(width) {
        let w = u32::from_le_bytes(r[4..8].try_into().unwrap());
        if w >> 26 & 1 == 0 {
            return false;
        }
        let mz = mz_word(w);
        if mz < prev {
            return false;
        }
        prev = mz;
    }
    true
}

fn mz_word(w: u32) -> f64 {
    (w & 0x07ff_ffff) as f64 * 2f64.powi((w >> 27) as i32 - 27)
}

/// The compressed intensity word of 4, 8 and 12 byte records.
pub(crate) fn intensity_word(u: u32) -> f64 {
    (u & 0x001f_ffff) as f64 * 2f64.powi(((u >> 22) & 0x1f) as i32 - 21)
}

impl FunctionData {
    fn open(dir: &Path, info: FunctionInfo, calibration: Option<Calibration>) -> io::Result<Self> {
        let stem = format!("_FUNC{:03}", info.number);
        let ion_mobility = find_ci(dir, &format!("{stem}.CDT")).is_some();
        let stats = match find_ci(dir, &format!("{stem}.STS")) {
            Some(p) => ScanStats::parse(std::fs::read(p)?).unwrap_or_default(),
            None => ScanStats::default(),
        };
        let (idx, dat) = (find_ci(dir, &format!("{stem}.IDX")), find_ci(dir, &format!("{stem}.DAT")));
        let (scans, dat) = match (idx, dat) {
            (Some(i), Some(d)) => {
                let size = std::fs::metadata(&d)?.len();
                (parse_idx(&std::fs::read(i)?, size)?, Some(File::open(d)?))
            }
            _ => (Vec::new(), None),
        };
        let mut this = Self { info, scans, stats, width: 8, calibration, ion_mobility, dat, whole: None };
        this.width = this.find_width()?;
        Ok(this)
    }

    fn find_width(&mut self) -> io::Result<usize> {
        // with record counts: the byte span per record
        for s in &self.scans {
            if let Some(n) = s.count {
                if n > 0 {
                    let bytes = s.end - s.offset;
                    if bytes % n as u64 == 0 && matches!(bytes / n as u64, 2 | 4 | 6 | 8 | 12) {
                        return Ok((bytes / n as u64) as usize);
                    }
                }
            }
        }
        // MRM without record counts: one intensity word per transition
        if self.info.function_type == function_type::MRM {
            return Ok(4);
        }
        // otherwise: the width under which the m/z words are valid
        let n = self.scans.len();
        let step = (n / 16).max(1);
        for i in (0..n).step_by(step) {
            let s = self.scans[i].clone();
            let buf = self.read_bytes(&s)?;
            let (a, b) = (mz_words_fit(&buf, 8), mz_words_fit(&buf, 12));
            if a != b && buf.len() >= 36 {
                return Ok(if a { 8 } else { 12 });
            }
        }
        Ok(8)
    }

    fn read_bytes(&mut self, s: &ScanEntry) -> io::Result<Vec<u8>> {
        let dat = self.dat.as_mut().ok_or_else(|| invalid("function without data file"))?;
        let mut buf = vec![0u8; (s.end - s.offset) as usize];
        dat.seek(SeekFrom::Start(s.offset))?;
        dat.read_exact(&mut buf)?;
        Ok(buf)
    }

    /// The (m/z, intensity) points of scan `index` (0-based).
    pub fn read_scan(&mut self, index: usize) -> io::Result<(Vec<f64>, Vec<f32>)> {
        let s = self.scans.get(index).cloned().ok_or_else(|| invalid("scan index out of range"))?;
        let buf = self.read_bytes(&s)?;
        let w = self.width;
        if !buf.len().is_multiple_of(w) {
            return Err(invalid(format!("scan of {} bytes for {w} byte records", buf.len())));
        }
        let n = buf.len() / w;
        let mut mz = Vec::with_capacity(n);
        let mut intensity = Vec::with_capacity(n);
        match w {
            6 => {
                for r in buf.as_chunks::<6>().0 {
                    let count = u16::from_le_bytes([r[0], r[1]]) as f64;
                    let (e, g) = ((r[2] >> 4) as i32, (r[2] & 0x0f) as i32);
                    let m = u32::from_le_bytes([r[3], r[4], r[5], 0]) as f64;
                    mz.push(m * 2f64.powi(e - 24));
                    intensity.push((count * 4f64.powi(g)) as f32);
                }
            }
            8 | 12 => {
                for r in buf.chunks_exact(w) {
                    intensity.push(intensity_word(u32::from_le_bytes(r[0..4].try_into().unwrap())) as f32);
                    mz.push(mz_word(u32::from_le_bytes(r[4..8].try_into().unwrap())));
                }
            }
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    format!("{w} byte records of function {} are not supported", self.info.number),
                ))
            }
        }
        if let (Some(c), false) = (&self.calibration, s.flags & 0x40 != 0) {
            for m in mz.iter_mut() {
                *m = c.apply(*m);
            }
        }
        Ok((mz, intensity))
    }

    /// MRM scans: the intensity of each transition.
    pub fn read_transitions(&mut self, index: usize) -> io::Result<Vec<f32>> {
        let s = self.scans.get(index).cloned().ok_or_else(|| invalid("scan index out of range"))?;
        let buf = self.read_bytes(&s)?;
        if self.width != 4 {
            return Err(invalid("not an MRM function"));
        }
        Ok(buf.as_chunks::<4>().0.iter().map(|r| intensity_word(u32::from_le_bytes(*r)) as f32).collect())
    }

    /// MRM: the intensity of transition `offset` in every scan. The data
    /// file is read once and kept.
    pub fn transition_trace(&mut self, offset: usize) -> io::Result<Vec<f32>> {
        if self.width != 4 {
            return Err(invalid("not an MRM function"));
        }
        if self.whole.is_none() {
            let dat = self.dat.as_mut().ok_or_else(|| invalid("function without data file"))?;
            let mut buf = Vec::new();
            dat.seek(SeekFrom::Start(0))?;
            dat.read_to_end(&mut buf)?;
            self.whole = Some(buf);
        }
        let buf = self.whole.as_ref().unwrap();
        Ok(self
            .scans
            .iter()
            .map(|s| {
                let at = s.offset as usize + 4 * offset;
                if (at + 4) as u64 <= s.end {
                    buf.get(at..at + 4)
                        .map(|b| intensity_word(u32::from_le_bytes(b.try_into().unwrap())) as f32)
                        .unwrap_or(0.0)
                } else {
                    0.0
                }
            })
            .collect())
    }

    /// Whether scans hold profile points (index flag bit 4) rather than
    /// centroids.
    pub fn is_profile(&self, index: usize) -> bool {
        self.scans.get(index).map(|s| s.flags & 0x10 != 0).unwrap_or(false)
    }
}

/// An analog detector channel (`_CHROMS.INF` and `_CHROnnn.DAT`), e.g.
/// pump pressure or a UV trace.
#[derive(Debug, Clone)]
pub struct AnalogChannel {
    /// 1-based channel number
    pub number: usize,
    pub description: String,
    pub unit: String,
    /// Minutes
    pub times: Vec<f64>,
    pub values: Vec<f32>,
}

fn read_analog(dir: &Path) -> io::Result<Vec<AnalogChannel>> {
    let Some(p) = find_ci(dir, "_CHROMS.INF") else { return Ok(Vec::new()) };
    let table = ScanStats::parse(std::fs::read(p)?)?;
    let mut out = Vec::new();
    for k in 0..table.len() {
        let Some(text) = table.raw(k, "Description") else { continue };
        // "<description>\0$CC$,<scale>,...,<unit>\0"
        let mut parts = text.split(|c| *c == 0);
        let description = String::from_utf8_lossy(parts.next().unwrap_or_default()).to_string();
        let format = String::from_utf8_lossy(parts.next().unwrap_or_default()).to_string();
        let unit = format.rsplit(',').next().unwrap_or_default().to_string();
        let Some(dat) = find_ci(dir, &format!("_CHRO{:03}.DAT", k + 1)) else { continue };
        let data = ScanStats::parse(std::fs::read(dat)?)?;
        let mut times = Vec::with_capacity(data.len());
        let mut values = Vec::with_capacity(data.len());
        for i in 0..data.len() {
            times.push(data.get(i, "Time").ok_or_else(|| invalid("analog channel without times"))?);
            values.push(data.get(i, "Intensity").ok_or_else(|| invalid("analog channel without values"))? as f32);
        }
        out.push(AnalogChannel { number: k + 1, description, unit, times, values });
    }
    Ok(out)
}

/// A `.raw` directory.
pub struct WatersRaw {
    pub path: PathBuf,
    pub functions: Vec<FunctionData>,
    pub analog: Vec<AnalogChannel>,
    pub header: HashMap<String, String>,
}

impl WatersRaw {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let path = path.as_ref().to_path_buf();
        let functns = find_ci(&path, "_FUNCTNS.INF").ok_or_else(|| invalid("_FUNCTNS.INF not found"))?;
        let b = std::fs::read(functns)?;
        if !b.len().is_multiple_of(416) {
            return Err(invalid("_FUNCTNS.INF is not a whole number of 416 byte records"));
        }
        let mut header = HashMap::new();
        let mut cals = HashMap::new();
        if let Some(h) = find_ci(&path, "_HEADER.TXT") {
            let text = String::from_utf8_lossy(&std::fs::read(h)?).into_owned();
            for line in text.lines() {
                let Some(rest) = line.strip_prefix("$$ ") else { continue };
                let Some((k, v)) = rest.split_once(':') else { continue };
                let (k, v) = (k.trim(), v.trim());
                if let Some(n) = k.strip_prefix("Cal Function ").and_then(|n| n.trim().parse::<usize>().ok()) {
                    let parts: Vec<&str> = v.split(',').map(|s| s.trim()).collect();
                    let kind = match parts.last() {
                        Some(&"T0") => CalibrationKind::T0,
                        Some(&"T1") => CalibrationKind::T1,
                        other => {
                            return Err(io::Error::new(
                                io::ErrorKind::Unsupported,
                                format!("calibration type {other:?} of function {n} is not supported"),
                            ))
                        }
                    };
                    let c: Result<Vec<f64>, _> = parts[..parts.len() - 1].iter().map(|s| s.parse::<f64>()).collect();
                    match c {
                        Ok(c) if !c.is_empty() => {
                            cals.insert(n, Calibration { kind, coefficients: c });
                        }
                        _ => return Err(invalid(format!("bad calibration for function {n}"))),
                    }
                } else {
                    header.insert(k.to_string(), v.to_string());
                }
            }
        }
        let mut functions = Vec::new();
        for (k, r) in b.as_chunks::<416>().0.iter().enumerate() {
            let info = FunctionInfo::parse(k + 1, r);
            functions.push(FunctionData::open(&path, info, cals.get(&(k + 1)).cloned())?);
        }
        let analog = match read_analog(&path) {
            Ok(a) => a,
            Err(e) => {
                log::warn!("{}: analog channels not read: {e}", path.display());
                Vec::new()
            }
        };
        Ok(Self { path, functions, analog, header })
    }
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn test_words() {
        // 6 byte record of an Xevo TQ-MS daughter scan: count 9668, m/z
        // exponent 7, intensity exponent 2 (factor 16)
        let r = [0xc4u8, 0x25, 0x72, 0xb4, 0xf3, 0x8f];
        assert_eq!(u16::from_le_bytes([r[0], r[1]]), 9668);
        assert_eq!(r[2] & 0x0f, 2);
        // intensity word of an SQD centroid: 1406.40234375
        assert_eq!(intensity_word(0x02d5_f99c), 1406.40234375);
        assert_eq!(mz_word(0x3f36_7828) > 0.0, true);
    }
}
