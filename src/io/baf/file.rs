//! The `analysis.baf` container.
//!
//! The file is a sequence of chunks, each `[u32 length][u32 tag]` followed
//! by its body, little endian, with tags of the form `bfa0xxxx`. Chunks that
//! hold other chunks give the offset of their first child, from the start of
//! the chunk, as a `u32` (where depends on the tag). The chunks used:
//!
//! | tag | content |
//! |---|---|
//! | `3001` | acquisition date at body offset 40; children `3003` (strings), `3002` (variable definitions) and `0006` (reference m/z calibrations, one per polarity) |
//! | `2001` | children `000d`: variables per acquisition key (scan begin and end, ...) |
//! | `2002` | one per spectrum: header (spectrum id, segment, retention time in ms, acquisition key), children `0001` (variables), `0005` (precursor m/z list, f32), `0006` (m/z calibration) |
//! | `1002` | line (centroid) spectrum: f64 sample indices then f32 (or, in the FT-ICR file studied, f64) intensities |
//! | `1001` | profile spectrum: f32 intensities, raw or compressed |
//!
//! A variable is a `u16` id and 8 bytes of value; its definition gives its
//! name and type (5: integer, 10: f64, 11: text).
//!
//! The m/z of a sample index comes from the spectrum's calibration. The
//! kinds found and checked:
//!
//! - time of flight, kinds 10 (plus a constant m/z shift) and 3;
//! - time of flight with temperature compensation and a polynomial second
//!   stage, kind `0x10003`: the same arithmetic as TSF calibration model 2
//!   (see `crate::io::bruker_tof`). The spectrum's chunk caches the first
//!   stage at its temperatures, but the cache is sometimes stale (a few
//!   spectra per file); Bruker's converters compute it from the reference
//!   calibration of the spectrum's polarity (kind `0x10002`, in the info
//!   chunk) and the spectrum's temperatures, and so does this reader. The
//!   temperature coefficients are those of the reference chunk, not the
//!   `TOF_DeviceTempGradient` variables, which can differ;
//! - Fourier transform ion cyclotron resonance, where index $i$ has
//!   frequency $f = s (1 - i / N)$ for sample rate $s$ and transient size
//!   $N$, and $m/z = ML_1 / (f + ML_2)$.
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

pub use crate::io::bruker_tof::MzCorrection;
use crate::io::bruker_tof::{temperature_factor, TofQuadratic};
pub use super::recalibration::Recalibration;

/// Options for [`BafFile::open_with`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BafOptions {
    /// Use the latest recalibration in `calibration.sqlite`, when the `.d`
    /// directory has one, as Bruker's converters do (default). Otherwise the
    /// calibration recorded at acquisition is used.
    pub apply_recalibration: bool,
}

impl Default for BafOptions {
    fn default() -> Self {
        Self { apply_recalibration: true }
    }
}

pub(crate) fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

fn unsupported(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::Unsupported, msg.into())
}

const TAG_HIGH: u32 = 0xbfa0;
const T_INFO: u16 = 0x3001;
const T_STRINGS: u16 = 0x3003;
const T_DEFS: u16 = 0x3002;
const T_KEY_VARS: u16 = 0x2001;
const T_KEY_VAR_GROUP: u16 = 0x000d;
const T_RECORD: u16 = 0x2002;
const T_VARS: u16 = 0x0001;
const T_PRECURSORS: u16 = 0x0005;
const T_CALIBRATION: u16 = 0x0006;
const T_PROFILE: u16 = 0x1001;
const T_LINE: u16 = 0x1002;

fn u16_at(b: &[u8], p: usize) -> io::Result<u16> {
    b.get(p..p + 2).map(|s| u16::from_le_bytes(s.try_into().unwrap())).ok_or_else(|| invalid("BAF chunk truncated"))
}

fn u32_at(b: &[u8], p: usize) -> io::Result<u32> {
    b.get(p..p + 4).map(|s| u32::from_le_bytes(s.try_into().unwrap())).ok_or_else(|| invalid("BAF chunk truncated"))
}

fn f32_at(b: &[u8], p: usize) -> io::Result<f32> {
    u32_at(b, p).map(f32::from_bits)
}

fn f64_at(b: &[u8], p: usize) -> io::Result<f64> {
    b.get(p..p + 8).map(|s| f64::from_le_bytes(s.try_into().unwrap())).ok_or_else(|| invalid("BAF chunk truncated"))
}

/// The chunks in `b[start..end]`: (offset, length, tag low half).
fn children(b: &[u8], start: usize, end: usize) -> io::Result<Vec<(usize, usize, u16)>> {
    let mut out = Vec::new();
    let mut p = start;
    while p + 8 <= end {
        let len = u32_at(b, p)? as usize;
        let tag = u32_at(b, p + 4)?;
        if len < 8 || p + len > end || tag >> 16 != TAG_HIGH {
            return Err(invalid(format!("BAF: bad chunk at {p} (length {len}, tag {tag:#x})")));
        }
        out.push((p, len, tag as u16));
        p += len;
    }
    Ok(out)
}

/// A variable's value type.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VarKind {
    Int,
    Float,
    Text,
    Other(u8),
}

/// A variable definition.
#[derive(Debug, Clone)]
pub struct VarDef {
    pub id: u16,
    pub kind: VarKind,
    pub name: String,
    pub group: String,
    pub display_name: String,
    /// Value names, as `value:name;...`.
    pub value_text: String,
    pub unit: String,
}

/// A variable value as stored: 8 bytes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RawValue(pub [u8; 8]);

impl RawValue {
    pub fn as_int(&self) -> i64 {
        i64::from_le_bytes(self.0)
    }
    pub fn as_f64(&self) -> f64 {
        f64::from_le_bytes(self.0)
    }
}

/// A typed variable value.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum VarValue {
    Int(i64),
    Float(f64),
}

impl VarValue {
    pub fn as_f64(&self) -> f64 {
        match self {
            VarValue::Int(v) => *v as f64,
            VarValue::Float(v) => *v,
        }
    }
}

type VarMap = HashMap<u16, RawValue>;

fn parse_vars(b: &[u8], p: usize, len: usize) -> io::Result<VarMap> {
    let hs = u32_at(b, p + 8)? as usize;
    let count = u32_at(b, p + 12)? as usize;
    if hs + 10 * count > len {
        return Err(invalid("BAF: variable list longer than its chunk"));
    }
    let mut vars = HashMap::with_capacity(count);
    for i in 0..count {
        let q = p + hs + 10 * i;
        vars.insert(u16_at(b, q)?, RawValue(b[q + 2..q + 10].try_into().unwrap()));
    }
    Ok(vars)
}

/// The m/z calibration of a spectrum.
#[derive(Debug, Clone, PartialEq)]
pub enum Calibration {
    /// Time of flight: `tof = index * timebase + delay`, solved for m/z from
    /// `tof = c0 + sqrt(1e12 / c1) sqrt(m) + c2 m`, then `m - shift`.
    Tof { delay: f64, timebase: f64, c0: f64, c1: f64, c2: f64, shift: f64 },
    /// FT-ICR, linear: `f = rate (1 - index / size)`, `m = ml1 / (f + ml2)`.
    FtLinear { ml1: f64, ml2: f64, rate: f64, size: f64 },
    /// Time of flight with temperature compensation and a polynomial second
    /// stage (kind `0x10003`). `c0`, `c1`, `c2` are the spectrum's cached
    /// first stage, already compensated for its `temperatures`. With a
    /// `reference` (attached by [`BafFile::open`]) the first stage is
    /// computed from the reference instead, as Bruker's converters do; see
    /// [`TofReference`].
    TofCorrected {
        delay: f64,
        timebase: f64,
        c0: f64,
        c1: f64,
        c2: f64,
        temperatures: (f64, f64),
        correction: MzCorrection,
        reference: Option<TofReference>,
        /// The spectrum's calibration in the latest state of
        /// `calibration.sqlite`, attached by [`BafFile::open_with`] when
        /// [`BafOptions::apply_recalibration`] is set; it replaces both the
        /// first stage and the correction.
        recalibration: Option<Recalibration>,
    },
}

/// A reference time-of-flight calibration (kind `0x10002`, one per
/// polarity in the info chunk): coefficients at the reference
/// `temperatures`, with temperature coefficients in ppm per degree.
#[derive(Debug, Clone, PartialEq)]
pub struct TofReference {
    /// 0: positive, 1: negative, as the first byte of an acquisition key.
    pub polarity: u8,
    pub c0: f64,
    pub c1: f64,
    pub c2: f64,
    pub temperatures: (f64, f64),
    pub coefficients: (f64, f64),
}

impl TofReference {
    /// Parse a calibration chunk of the info chunk; `None` if it is not of
    /// kind `0x10002`.
    ///
    /// Body: `[16][0x10002]`, f64 delay, timebase, c0, c1, c2, `[1]
    /// [512 + polarity]`, then the second stage, and at the end
    /// a block `[0xcfa1][60][1][3][28][44][0x20002]` followed by f64
    /// $T_1$, $T_2$, $dC_1$, $dC_2$.
    pub fn parse(b: &[u8]) -> io::Result<Option<Self>> {
        if u32_at(b, 8)? != 16 || u32_at(b, 12)? != 0x10002 {
            return Ok(None);
        }
        let n = b.len();
        let tail = (0..7).map(|k| u32_at(b, n.wrapping_sub(60) + 4 * k)).collect::<io::Result<Vec<u32>>>();
        let word = u32_at(b, 60)?;
        match tail {
            Ok(t) if n >= 124 && t == [0xcfa1, 60, 1, 3, 28, 44, 0x20002] && u32_at(b, 56)? == 1 && (word == 512 || word == 513) => {}
            _ => return Err(unsupported("BAF reference time-of-flight calibration of an unknown layout")),
        }
        Ok(Some(Self {
            polarity: (word - 512) as u8,
            c0: f64_at(b, 32)?,
            c1: f64_at(b, 40)?,
            c2: f64_at(b, 48)?,
            temperatures: (f64_at(b, n - 32)?, f64_at(b, n - 24)?),
            coefficients: (f64_at(b, n - 16)?, f64_at(b, n - 8)?),
        }))
    }
}

impl Calibration {
    /// Parse a calibration chunk (tag `0006`), including its 8 byte chunk
    /// header.
    pub fn parse(b: &[u8]) -> io::Result<Self> {
        let w = |i: usize| u32_at(b, 8 + 4 * i);
        let d = |p: usize| f64_at(b, p);
        if w(0)? == 16 && (w(1)? == 10 || w(1)? == 3) {
            // body: [16][kind] then f64 delay, timebase, c0, c1, c2; kind 10
            // follows them with f64 (0), shift, kind 3 has no shift (checked
            // against ProteoWizard on a timsTOF Pro file run without TIMS)
            let p = 16;
            let shift = if w(1)? == 10 {
                let unknown = d(p + 40)?;
                if unknown != 0.0 {
                    return Err(unsupported(format!(
                        "BAF time-of-flight calibration with term {unknown} (only 0 was seen)"
                    )));
                }
                d(p + 48)?
            } else {
                0.0
            };
            return Ok(Calibration::Tof {
                delay: d(p)?,
                timebase: d(p + 8)?,
                c0: d(p + 16)?,
                c1: d(p + 24)?,
                c2: d(p + 32)?,
                shift,
            });
        }
        if w(0)? == 16 && w(1)? == 0x10003 {
            // body: [16][0x10003], f64 delay, timebase, c0, c1, c2, [1] (0
            // in Baf2Sql's copy), f64 t1, then the second stage: f64 c0 and c2 again (refined; not
            // used by Bruker's converters in the files checked), low, high,
            // [u16 1][u16 n][40], n f64 coefficients; at the end a block
            // [0xcfa0][36][2 or 3][20][2] f64 t1, t2
            let n = b.len();
            let count = u16_at(b, 102)? as usize;
            let tail = [u32_at(b, n.wrapping_sub(36))?, u32_at(b, n - 32)?, u32_at(b, n - 24)?, u32_at(b, n - 20)?];
            if u32_at(b, 56)? > 1 || u16_at(b, 100)? != 1 || u32_at(b, 104)? != 40 || 108 + 8 * count > n - 36 || tail != [0xcfa0, 36, 20, 2] {
                return Err(unsupported("BAF time-of-flight calibration (kind 0x10003) of an unknown layout"));
            }
            let p = 16;
            return Ok(Calibration::TofCorrected {
                delay: d(p)?,
                timebase: d(p + 8)?,
                c0: d(p + 16)?,
                c1: d(p + 24)?,
                c2: d(p + 32)?,
                temperatures: (d(n - 16)?, d(n - 8)?),
                correction: MzCorrection {
                    low: d(84)?,
                    high: d(92)?,
                    coefficients: (0..count).map(|k| d(108 + 8 * k)).collect::<io::Result<Vec<f64>>>()?,
                },
                reference: None,
                recalibration: None,
            });
        }
        if w(1)? == 257 && w(2)? == 4 {
            // body: [0 or 16][257][4] f64 ml3, ml2, ml1, [?][size][1] f64
            // low frequency, rate; checked against ProteoWizard on a solariX
            // (CsI) and a solariX XR file
            let p = 20;
            return Ok(Calibration::FtLinear {
                ml2: d(p + 8)?,
                ml1: d(p + 16)?,
                size: u32_at(b, p + 28)? as f64,
                rate: d(p + 44)?,
            });
        }
        Err(unsupported(format!(
            "BAF m/z calibration of an unknown kind ({:#x} {:#x} {:#x})",
            w(0)?,
            w(1)?,
            w(2)?
        )))
    }

    /// A function from sample index to m/z, with the per-spectrum terms
    /// computed once.
    pub fn converter(&self) -> Box<dyn Fn(f64) -> f64 + '_> {
        match self {
            Calibration::TofCorrected { recalibration: Some(r), .. } => {
                let first = TofQuadratic::new(r.c0, r.c1, r.c2, 1.0);
                Box::new(move |i| r.correction.apply(first.mz(i * r.timebase + r.delay)))
            }
            Calibration::TofCorrected { delay, timebase, c0, c1, c2, temperatures, correction, reference, recalibration: None } => {
                let first = match reference {
                    Some(r) => TofQuadratic::new(r.c0, r.c1, r.c2, temperature_factor(r.temperatures, *temperatures, r.coefficients)),
                    None => TofQuadratic::new(*c0, *c1, *c2, 1.0),
                };
                Box::new(move |i| correction.apply(first.mz(i * timebase + delay)))
            }
            _ => Box::new(move |i| self.mz(i)),
        }
    }

    /// The m/z of a (fractional) sample index.
    pub fn mz(&self, index: f64) -> f64 {
        match *self {
            Calibration::Tof { delay, timebase, c0, c1, c2, shift } => {
                let tof = index * timebase + delay;
                let linear = (1.0e12 / c1).sqrt();
                let c = c0 - tof;
                let s = if c2 == 0.0 {
                    -c / linear
                } else {
                    (-linear + (linear * linear - 4.0 * c2 * c).sqrt()) / (2.0 * c2)
                };
                s * s - shift
            }
            Calibration::FtLinear { ml1, ml2, rate, size } => {
                let f = rate - index * (rate / size);
                ml1 / (f + ml2)
            }
            Calibration::TofCorrected { .. } => self.converter()(index),
        }
    }
}

/// The acquisition key of a spectrum: four bytes, of which the first is the
/// polarity and the third the scan mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct AcquisitionKey(pub [u8; 4]);

impl AcquisitionKey {
    /// 0 positive, 1 negative.
    pub fn polarity(&self) -> u8 {
        self.0[0]
    }
    pub fn acquisition_mode(&self) -> u8 {
        self.0[1]
    }
    /// 0 MS, 1 MS/MS, 2 MS-MS/MS, 3 MRM, 4 auto MS/MS, 5 broadband CID
    /// (from the `Mode_ScanMode` definition).
    pub fn scan_mode(&self) -> u8 {
        self.0[2]
    }
}

/// A spectrum's record.
#[derive(Debug, Clone)]
pub struct SpectrumRecord {
    pub id: u32,
    pub segment: u32,
    pub time_ms: u32,
    pub key: AcquisitionKey,
    pub vars: VarMap,
    /// Precursor m/z, one per MS/MS step.
    pub precursors: Vec<f32>,
    pub calibration: Option<Calibration>,
    pub line: Option<u64>,
    pub profile: Option<u64>,
}

impl SpectrumRecord {
    pub fn ms_level(&self) -> u8 {
        1 + self.precursors.len() as u8
    }
}

/// The summary in a line chunk header.
#[derive(Debug, Clone, Copy)]
pub struct LineSummary {
    pub count: usize,
    pub max_intensity: f32,
    /// Sum of the line intensities, accumulated in f32 in index order.
    pub sum_intensity: f32,
}

/// Descriptive strings of the acquisition.
#[derive(Debug, Clone, Default)]
pub struct Info {
    pub original_path: String,
    pub instrument: String,
    pub operator: String,
    pub software: String,
    pub software_version: String,
    pub method: String,
    pub sample_name: String,
    pub description: String,
    /// Acquisition start, UTC, and the offset of local time in minutes.
    pub acquired: Option<(jiff::Timestamp, i16)>,
}

/// An opened `analysis.baf`.
pub struct BafFile {
    pub path: PathBuf,
    file: File,
    pub info: Info,
    pub definitions: HashMap<u16, VarDef>,
    names: HashMap<String, u16>,
    key_vars: HashMap<AcquisitionKey, VarMap>,
    /// Sorted by id.
    pub spectra: Vec<SpectrumRecord>,
    /// The reference time-of-flight calibrations of the info chunk.
    pub references: Vec<TofReference>,
    /// The `calibration.sqlite` state applied to the spectra, if any.
    pub recalibration_state: Option<i64>,
}

fn read_exact_at(f: &mut File, offset: u64, n: usize) -> io::Result<Vec<u8>> {
    let mut buf = vec![0u8; n];
    f.seek(SeekFrom::Start(offset))?;
    f.read_exact(&mut buf)?;
    Ok(buf)
}

/// The BAF file of a `.d` directory, or the path itself.
pub fn baf_path(path: &Path) -> Option<PathBuf> {
    if path.is_dir() {
        ["analysis.baf", "Analysis.baf"].iter().map(|n| path.join(n)).find(|p| p.is_file())
    } else {
        Some(path.to_path_buf())
    }
}

/// Whether the file starts with a BAF chunk.
pub fn sniff(path: &Path) -> bool {
    let mut head = [0u8; 8];
    File::open(path).and_then(|mut f| f.read_exact(&mut head)).is_ok()
        && u32::from_le_bytes(head[4..8].try_into().unwrap()) == 0xbfa0_0009
}

fn cstr(b: &[u8], p: usize) -> String {
    let s = b.get(p..).unwrap_or_default();
    let end = s.iter().position(|c| *c == 0).unwrap_or(s.len());
    String::from_utf8_lossy(&s[..end]).into_owned()
}

impl BafFile {
    /// Open with the default [`BafOptions`].
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        Self::open_with(path, &BafOptions::default())
    }

    pub fn open_with<P: AsRef<Path>>(path: P, options: &BafOptions) -> io::Result<Self> {
        let path = baf_path(path.as_ref())
            .ok_or_else(|| invalid(format!("{}: no analysis.baf", path.as_ref().display())))?;
        let mut file = File::open(&path)?;
        let size = file.metadata()?.len();
        let mut this = Self {
            path,
            file: file.try_clone()?,
            info: Info::default(),
            definitions: HashMap::new(),
            names: HashMap::new(),
            key_vars: HashMap::new(),
            spectra: Vec::new(),
            references: Vec::new(),
            recalibration_state: None,
        };
        let mut lines = HashMap::new();
        let mut profiles = HashMap::new();
        let mut offset = 0u64;
        let mut head = [0u8; 16];
        while offset + 8 <= size {
            file.seek(SeekFrom::Start(offset))?;
            let n = (size - offset).min(16) as usize;
            file.read_exact(&mut head[..n])?;
            let len = u32::from_le_bytes(head[0..4].try_into().unwrap()) as u64;
            let tag = u32::from_le_bytes(head[4..8].try_into().unwrap());
            if len < 8 || offset + len > size || tag >> 16 != TAG_HIGH {
                return Err(invalid(format!("BAF: bad chunk at {offset} (length {len}, tag {tag:#x})")));
            }
            match tag as u16 {
                T_INFO => {
                    let b = read_exact_at(&mut file, offset, len as usize)?;
                    this.read_info(&b)?;
                }
                T_KEY_VARS => {
                    let b = read_exact_at(&mut file, offset, len as usize)?;
                    this.read_key_vars(&b)?;
                }
                T_RECORD => {
                    let b = read_exact_at(&mut file, offset, len as usize)?;
                    this.spectra.push(Self::read_record(&b)?);
                }
                T_LINE | T_PROFILE if n >= 16 => {
                    let id = u32::from_le_bytes(head[12..16].try_into().unwrap());
                    let map = if tag as u16 == T_LINE { &mut lines } else { &mut profiles };
                    if map.insert(id, offset).is_some() {
                        return Err(invalid(format!("BAF: two data chunks of one kind for spectrum {id}")));
                    }
                }
                _ => {}
            }
            offset += len;
        }
        this.spectra.sort_by_key(|s| s.id);
        for s in this.spectra.iter_mut() {
            if let Some(Calibration::TofCorrected { reference, .. }) = &mut s.calibration {
                let polarity = s.key.0[0];
                let r = this.references.iter().find(|r| r.polarity == polarity).ok_or_else(|| {
                    unsupported(format!("BAF spectrum {}: no reference calibration for its polarity", s.id))
                })?;
                *reference = Some(r.clone());
            }
            s.line = lines.remove(&s.id);
            s.profile = profiles.remove(&s.id);
        }
        if options.apply_recalibration {
            this.attach_recalibration()?;
        }
        Ok(this)
    }

    /// Attach the latest state of `calibration.sqlite`. Every spectrum with a
    /// calibration must have the two-stage time-of-flight kind and a mapped
    /// recalibration, and every mapped spectrum must exist: other cases were
    /// not seen.
    fn attach_recalibration(&mut self) -> io::Result<()> {
        let dir = self.path.parent().unwrap_or(Path::new("."));
        let Some((state, mut map)) = super::recalibration::read_latest(dir)? else { return Ok(()) };
        let refuse = super::recalibration::unsupported;
        for s in self.spectra.iter_mut() {
            match &mut s.calibration {
                Some(Calibration::TofCorrected { recalibration, .. }) => {
                    let r = map.remove(&s.id).ok_or_else(|| refuse(format!("no calibration for spectrum {}", s.id)))?;
                    *recalibration = Some(r);
                }
                // no m/z to compute
                None => {
                    map.remove(&s.id);
                }
                _ => return Err(refuse(format!("spectrum {} is not of the two-stage time-of-flight kind", s.id))),
            }
        }
        if let Some(id) = map.keys().min() {
            return Err(refuse(format!("calibration for spectrum {id}, which the BAF does not have")));
        }
        self.recalibration_state = Some(state);
        Ok(())
    }

    fn read_info(&mut self, b: &[u8]) -> io::Result<()> {
        // acquisition time: day, month, year, offset of local time (min),
        // ms, s, min, h (UTC)
        let t = 8 + 40;
        if let Some(d) = b.get(t..t + 12) {
            let year = u16::from_le_bytes([d[2], d[3]]) as i16;
            let tz = i16::from_le_bytes([d[4], d[5]]);
            let ms = u16::from_le_bytes([d[6], d[7]]) as i32;
            let dt = jiff::civil::DateTime::new(year, d[1] as i8, d[0] as i8, d[10] as i8, d[9] as i8, d[8] as i8, ms * 1_000_000);
            if let Ok(ts) = dt.and_then(|dt| jiff::tz::Offset::UTC.to_timestamp(dt)) {
                self.info.acquired = Some((ts, tz));
            }
        }
        let first = u32_at(b, 16)? as usize;
        for (p, len, tag) in children(b, first, b.len())? {
            match tag {
                T_STRINGS => {
                    let hs = u32_at(b, p + 8)? as usize;
                    let s = &b[p..p + len];
                    let field = |i: usize| -> io::Result<String> {
                        let o = u32_at(s, 12 + 4 * i)? as usize;
                        Ok(if o == 0 { String::new() } else { cstr(s, o) })
                    };
                    self.info.original_path = cstr(s, hs);
                    self.info.instrument = field(0)?;
                    self.info.operator = field(1)?;
                    self.info.software = field(2)?;
                    self.info.software_version = field(3)?;
                    self.info.method = field(4)?;
                    self.info.sample_name = field(7)?;
                    self.info.description = field(8)?;
                }
                T_CALIBRATION => {
                    if let Some(r) = TofReference::parse(&b[p..p + len])? {
                        if self.references.iter().any(|q| q.polarity == r.polarity) {
                            return Err(unsupported("BAF: two reference calibrations of one polarity"));
                        }
                        self.references.push(r);
                    }
                }
                T_DEFS => {
                    let hs = u16_at(b, p + 8)? as usize;
                    let count = u16_at(b, p + 10)? as usize;
                    let mut r = p + hs;
                    for _ in 0..count {
                        let el = u16_at(b, r)? as usize;
                        if el < 20 || r + el > p + len {
                            return Err(invalid("BAF: bad variable definition"));
                        }
                        let e = &b[r..r + el];
                        let s = |i: usize| -> io::Result<String> {
                            let o = u16_at(e, 8 + 2 * i)? as usize;
                            Ok(if o == 0 { String::new() } else { cstr(e, o) })
                        };
                        let kind = match e[4] {
                            5 => VarKind::Int,
                            10 => VarKind::Float,
                            11 => VarKind::Text,
                            k => VarKind::Other(k),
                        };
                        let def = VarDef {
                            id: u16_at(e, 2)?,
                            kind,
                            name: s(0)?,
                            group: s(1)?,
                            display_name: s(2)?,
                            value_text: s(3)?,
                            unit: s(5)?,
                        };
                        self.names.insert(def.name.clone(), def.id);
                        self.definitions.insert(def.id, def);
                        r += el;
                    }
                }
                _ => {}
            }
        }
        Ok(())
    }

    fn read_key_vars(&mut self, b: &[u8]) -> io::Result<()> {
        let first = u32_at(b, 8)? as usize;
        for (p, len, tag) in children(b, first, b.len())? {
            if tag == T_KEY_VAR_GROUP {
                let key = AcquisitionKey(b[p + 16..p + 20].try_into().unwrap());
                let vars = parse_vars(b, p, len)?;
                self.key_vars.entry(key).or_default().extend(vars);
            }
        }
        Ok(())
    }

    fn read_record(b: &[u8]) -> io::Result<SpectrumRecord> {
        let hs = u32_at(b, 8)? as usize;
        let mut rec = SpectrumRecord {
            segment: u32_at(b, 12)?,
            id: u32_at(b, 16)?,
            time_ms: u32_at(b, 24)?,
            key: AcquisitionKey(b.get(32..36).ok_or_else(|| invalid("BAF record truncated"))?.try_into().unwrap()),
            vars: HashMap::new(),
            precursors: Vec::new(),
            calibration: None,
            line: None,
            profile: None,
        };
        for (p, len, tag) in children(b, hs, b.len())? {
            match tag {
                T_VARS => rec.vars = parse_vars(b, p, len)?,
                T_PRECURSORS => {
                    let n = u32_at(b, p + 12)? as usize;
                    rec.precursors = (0..n).map(|i| f32_at(b, p + 16 + 4 * i)).collect::<io::Result<_>>()?;
                }
                T_CALIBRATION => rec.calibration = Some(Calibration::parse(&b[p..p + len])?),
                _ => {}
            }
        }
        Ok(rec)
    }

    pub fn len(&self) -> usize {
        self.spectra.len()
    }

    pub fn is_empty(&self) -> bool {
        self.spectra.is_empty()
    }

    /// The id of a variable by its name.
    pub fn variable_id(&self, name: &str) -> Option<u16> {
        self.names.get(name).copied()
    }

    /// The variables of the spectrum's acquisition key. The key in a
    /// spectrum record and in the variable groups differ in the order of the
    /// last two bytes in the files studied; both are tried.
    fn key_vars(&self, key: AcquisitionKey) -> Option<&VarMap> {
        let k = key.0;
        self.key_vars.get(&key).or_else(|| self.key_vars.get(&AcquisitionKey([k[0], k[1], k[3], k[2]])))
    }

    /// A variable of a spectrum, from its record or else from its
    /// acquisition key's group.
    pub fn variable(&self, spectrum: &SpectrumRecord, name: &str) -> Option<VarValue> {
        let id = self.variable_id(name)?;
        let raw = spectrum.vars.get(&id).or_else(|| self.key_vars(spectrum.key).and_then(|v| v.get(&id)))?;
        match self.definitions.get(&id)?.kind {
            VarKind::Int => Some(VarValue::Int(raw.as_int())),
            VarKind::Float => Some(VarValue::Float(raw.as_f64())),
            _ => None,
        }
    }

    fn data_chunk(&mut self, offset: u64) -> io::Result<Vec<u8>> {
        let head = read_exact_at(&mut self.file, offset, 8)?;
        let len = u32::from_le_bytes(head[0..4].try_into().unwrap()) as usize;
        read_exact_at(&mut self.file, offset, len)
    }

    /// The summary of a line spectrum without reading its arrays.
    pub fn line_summary(&mut self, index: usize) -> io::Result<Option<LineSummary>> {
        let Some(offset) = self.spectra[index].line else { return Ok(None) };
        let b = read_exact_at(&mut self.file, offset, 52)?;
        Ok(Some(LineSummary {
            count: u32_at(&b, 24)? as usize,
            max_intensity: f32_at(&b, 44)?,
            sum_intensity: f32_at(&b, 48)?,
        }))
    }

    /// The sample indices and intensities of the line spectrum.
    pub fn line_arrays(&mut self, index: usize) -> io::Result<Option<(Vec<f64>, Vec<f32>)>> {
        let Some(offset) = self.spectra[index].line else { return Ok(None) };
        let b = self.data_chunk(offset)?;
        let hs = u32_at(&b, 8)? as usize;
        let n = u32_at(&b, 24)? as usize;
        if u32_at(&b, hs)? as usize != n {
            return Err(invalid("BAF line spectrum: inconsistent point counts"));
        }
        // the sub-header lists the offsets (from `hs`) of the arrays: the
        // sample indices, the intensities, then (some files) a third f32
        // array; each array is f32 or f64, as its size says
        if n == 0 {
            return Ok(Some((Vec::new(), Vec::new())));
        }
        let sub = u32_at(&b, hs + 4)? as usize;
        let mut offsets = Vec::new();
        for k in 1..sub / 4 {
            let o = u32_at(&b, hs + 4 * k)? as usize;
            if o == 0 || o >= b.len() - hs {
                break;
            }
            offsets.push(hs + o);
        }
        offsets.push(b.len());
        if offsets.len() < 3 || offsets.windows(2).any(|w| w[0] >= w[1]) {
            return Err(invalid("BAF line spectrum: unknown array layout"));
        }
        let width = |k: usize| -> io::Result<usize> {
            let size = offsets[k + 1] - offsets[k];
            match size {
                _ if size == 4 * n => Ok(4),
                _ if size == 8 * n => Ok(8),
                _ => Err(invalid(format!("BAF line spectrum: {size} bytes for an array of {n} points"))),
            }
        };
        let read = |k: usize| -> io::Result<Vec<f64>> {
            let (start, w) = (offsets[k], width(k)?);
            (0..n)
                .map(|i| if w == 8 { f64_at(&b, start + 8 * i) } else { f32_at(&b, start + 4 * i).map(f64::from) })
                .collect()
        };
        let idx = read(0)?;
        let ints = read(1)?.into_iter().map(|v| v as f32).collect();
        Ok(Some((idx, ints)))
    }

    /// Whether the profile spectrum is stored in a layout this reader knows
    /// (raw f32 intensities; the compressed form is not supported).
    pub fn profile_readable(&mut self, index: usize) -> io::Result<bool> {
        let Some(offset) = self.spectra[index].profile else { return Ok(false) };
        let b = read_exact_at(&mut self.file, offset, 24)?;
        Ok(b[20] == 9)
    }

    /// The profile intensities, one per sample index from 0.
    pub fn profile_intensities(&mut self, index: usize) -> io::Result<Option<Vec<f32>>> {
        let Some(offset) = self.spectra[index].profile else { return Ok(None) };
        let b = self.data_chunk(offset)?;
        if b[20] != 9 {
            return Err(unsupported(format!(
                "BAF profile spectrum {} is compressed (format {:02x}{:02x}{:02x}{:02x}), which is not supported",
                self.spectra[index].id, b[20], b[21], b[22], b[23]
            )));
        }
        let hs = u32_at(&b, 8)? as usize;
        let n = u32_at(&b, 24)? as usize;
        if hs + 4 * n != b.len() {
            return Err(invalid("BAF profile spectrum: length does not match its point count"));
        }
        Ok(Some((0..n).map(|i| f32_at(&b, hs + 4 * i)).collect::<io::Result<Vec<_>>>()?))
    }

    fn calibration(&self, index: usize) -> io::Result<&Calibration> {
        let s = &self.spectra[index];
        s.calibration.as_ref().ok_or_else(|| invalid(format!("BAF spectrum {} has no m/z calibration", s.id)))
    }

    /// The line spectrum as m/z and intensity.
    pub fn line_spectrum(&mut self, index: usize) -> io::Result<Option<(Vec<f64>, Vec<f32>)>> {
        let Some((idx, ints)) = self.line_arrays(index)? else { return Ok(None) };
        let mz = self.calibration(index)?.converter();
        Ok(Some((idx.iter().map(|i| mz(*i)).collect(), ints)))
    }

    /// The profile spectrum as m/z and intensity.
    pub fn profile_spectrum(&mut self, index: usize) -> io::Result<Option<(Vec<f64>, Vec<f32>)>> {
        let Some(ints) = self.profile_intensities(index)? else { return Ok(None) };
        let mz = self.calibration(index)?.converter();
        Ok(Some(((0..ints.len()).map(|i| mz(i as f64)).collect(), ints)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ft_linear() {
        // index 0 is the sample rate itself
        let cal = Calibration::FtLinear { ml1: 1.0e8, ml2: 0.0, rate: 1.0e5, size: 1000.0 };
        assert_eq!(cal.mz(0.0), 1000.0);
        assert_eq!(cal.mz(500.0), 2000.0);
    }

    /// Spectrum 2674 of MetaboLights MTBLS5163 (maXis), whose cached first
    /// stage is stale: (sample index, m/z of the ProteoWizard/Baf2Sql mzML,
    /// 64 bit) below, inside and above the correction range.
    #[test]
    fn test_tof_corrected_vs_bruker() {
        let reference = TofReference {
            polarity: 0,
            c0: 329.2821476388763,
            c1: 425269.6975582275,
            c2: -0.0006802386333007213,
            temperatures: (38.33482582847266, 34.85852487486846),
            coefficients: (80.0, 0.0),
        };
        let mut cal = Calibration::TofCorrected {
            delay: 10592.0,
            timebase: 0.19999999999999998,
            c0: 329.2821476388763,
            c1: 425272.66901573486,
            c2: -0.0006802338803496361,
            temperatures: (38.24763058966926, 34.68994192120054),
            correction: MzCorrection {
                low: 225.951493,
                high: 839.838308,
                coefficients: vec![
                    -0.00556302835445952,
                    2.641025010008491e-05,
                    1.870348005228073e-07,
                    -1.617260690040806e-09,
                    4.339488771573161e-12,
                    -5.004061994595446e-15,
                    2.115247573186514e-18,
                ],
            },
            reference: None,
            recalibration: None,
        };
        let cases = [
            (13214.987434913575, 70.83287572244168),
            (70717.84537707079, 253.32435357259249),
            (156489.34631702077, 734.584371049632),
            (242361.00568415248, 1467.151542715874),
        ];
        // the stale cached stage is about 0.01 ppm off
        for (index, expected) in cases {
            let rel = (cal.mz(index) / expected - 1.0).abs();
            assert!(rel > 5e-9 && rel < 5e-8, "{rel}");
        }
        if let Calibration::TofCorrected { reference: r, .. } = &mut cal {
            *r = Some(reference);
        }
        for (index, expected) in cases {
            let rel = (cal.mz(index) / expected - 1.0).abs();
            assert!(rel < 2e-15, "index {index}: {} vs {expected}", cal.mz(index));
        }
    }

    #[test]
    fn test_tof_roundtrip() {
        let (delay, timebase, c0, c1, c2, shift) = (29440.0, 0.2, 334.4, 159064.7, 2.1e-4, -0.0058);
        let cal = Calibration::Tof { delay, timebase, c0, c1, c2, shift };
        let m: f64 = 600.0;
        let tof = c0 + (1.0e12 / c1).sqrt() * m.sqrt() + c2 * m;
        let index = (tof - delay) / timebase;
        let got = cal.mz(index);
        // the root formula loses some digits to cancellation
        assert!((got - (m - shift)).abs() < 1e-7, "{got}");
    }
}
