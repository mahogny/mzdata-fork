//! The legacy SCIEX `.wiff` container and its `.wiff.scan` companion.
//!
//! See the module documentation of [`crate::io::sciex`] for what is known
//! about the layout and how it was checked.
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

pub(crate) fn invalid<E: Into<Box<dyn std::error::Error + Send + Sync>>>(e: E) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, e)
}

fn u16_at(b: &[u8], at: usize) -> io::Result<u16> {
    b.get(at..at + 2)
        .map(|s| u16::from_le_bytes(s.try_into().unwrap()))
        .ok_or_else(|| invalid(format!("short read at {at}")))
}

fn u32_at(b: &[u8], at: usize) -> io::Result<u32> {
    b.get(at..at + 4)
        .map(|s| u32::from_le_bytes(s.try_into().unwrap()))
        .ok_or_else(|| invalid(format!("short read at {at}")))
}

fn f32_at(b: &[u8], at: usize) -> io::Result<f32> {
    b.get(at..at + 4)
        .map(|s| f32::from_le_bytes(s.try_into().unwrap()))
        .ok_or_else(|| invalid(format!("short read at {at}")))
}

fn f64_at(b: &[u8], at: usize) -> io::Result<f64> {
    b.get(at..at + 8)
        .map(|s| f64::from_le_bytes(s.try_into().unwrap()))
        .ok_or_else(|| invalid(format!("short read at {at}")))
}

/// Size of the header of every stream holding records (`Idx`,
/// `DDERealTimeData`, the calibration streams).
const STREAM_HEADER: usize = 32;
/// Size of one `Idx` record.
const IDX_RECORD: usize = 54;
/// Size of the header of the `.wiff.scan` file.
const SCAN_FILE_HEADER: u64 = 48;
/// Size of one precursor slot in `DDERealTimeData`.
const DDE_SLOT: usize = 32;

/// One record of `SampleSubtree/Sample<n>/Idx`: where a scan's block is
/// in the `.wiff.scan` file and its summary values.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IdxRecord {
    /// Offset of the block, counted from the end of the `.wiff.scan` header.
    pub offset: u32,
    /// Size of the block in bytes; 0 when the scan was not acquired.
    pub size: u32,
    /// Scan start time in milliseconds.
    pub time_ms: f64,
    /// Total ion current as the instrument recorded it.
    pub tic: f64,
    /// Base peak intensity as the instrument recorded it.
    pub base_peak_intensity: f64,
}

impl IdxRecord {
    fn parse(b: &[u8]) -> io::Result<Self> {
        Ok(Self {
            offset: u32_at(b, 0x00)?,
            size: u32_at(b, 0x04)?,
            time_ms: f64_at(b, 0x08)?,
            tic: f64_at(b, 0x12)?,
            base_peak_intensity: f64_at(b, 0x1a)?,
        })
    }
}

/// The kind of an experiment, from `ExperimentHeader` offset 176.
///
/// Only the values seen with a reference are named; others are kept as
/// [`ExperimentKind::Other`] and their scans are skipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ExperimentKind {
    /// TOF MS survey scan (value 1).
    TofMs,
    /// TOF product ion scan (value 5).
    TofProductIon,
    Other(u32),
}

impl ExperimentKind {
    fn from_code(v: u32) -> Self {
        match v {
            1 => Self::TofMs,
            5 => Self::TofProductIon,
            v => Self::Other(v),
        }
    }

    pub fn ms_level(&self) -> Option<u8> {
        match self {
            Self::TofMs => Some(1),
            Self::TofProductIon => Some(2),
            Self::Other(_) => None,
        }
    }
}

/// A named method parameter (`ParameterData`): a ramp from `start` to `stop`.
#[derive(Debug, Clone, PartialEq)]
pub struct MethodParameter {
    pub name: String,
    pub start: f32,
    pub stop: f32,
}

impl MethodParameter {
    fn parse(b: &[u8]) -> io::Result<Self> {
        let n = u16_at(b, 34)? as usize;
        let raw = b.get(36..36 + n).ok_or_else(|| invalid("parameter name runs past the stream"))?;
        let units: Vec<u16> = raw.chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]])).collect();
        let name = String::from_utf16(&units).map_err(|e| invalid(e.to_string()))?;
        Ok(Self { name, start: f32_at(b, 36 + n)?, stop: f32_at(b, 40 + n)? })
    }
}

/// One experiment of the acquisition method (period 1).
#[derive(Debug, Clone, PartialEq)]
pub struct Experiment {
    pub kind: ExperimentKind,
    /// Time bins per stored point step, times four (4 for a TOF MS scan, 8
    /// for a product ion scan with bins summed in pairs).
    pub step: u32,
    pub scan_low: f64,
    pub scan_high: f64,
    pub ion_source: Vec<MethodParameter>,
}

impl Experiment {
    /// The polarity from the sign of the ion spray voltage (`IS`), if the
    /// method stores one. Only positive voltages have been seen with a
    /// reference.
    pub fn positive(&self) -> Option<bool> {
        self.ion_source.iter().find(|p| p.name == "IS" || p.name == "ISVF").map(|p| p.start >= 0.0)
    }
}

/// The time of flight calibration of a sample.
///
/// A stored point at bin position `x` (see [`decode_block`]) has
/// $\sqrt{m/z} = A (t X - B)$ with $X = s + k (x - s)$, where $s$ is the
/// block's start value, $k$ the experiment's [`Experiment::step`], $t$ the
/// TDC bin width and $(A, B)$ the calibration pair.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TofCalibration {
    pub a: f64,
    pub b: f64,
    pub tdc_bin: f64,
}

impl TofCalibration {
    pub fn mz(&self, start: u32, step: u32, position: u64) -> f64 {
        let x = start as f64 + step as f64 * (position as f64 - start as f64);
        let r = self.a * (self.tdc_bin * x - self.b);
        r * r
    }
}

/// One sample (injection) of a `.wiff` file.
#[derive(Debug, Clone)]
pub struct WiffSample {
    /// 1-based sample number, as used in native ids.
    pub number: usize,
    pub records: Vec<IdxRecord>,
    pub experiments: Vec<Experiment>,
    pub calibration: Option<TofCalibration>,
    /// `DDERealTimeData`: per cycle, one precursor slot for every experiment
    /// after the first.
    dde: Vec<u8>,
}

impl WiffSample {
    /// Cycle (1-based) and experiment (1-based) of an `Idx` record.
    pub fn cycle_experiment(&self, record: usize) -> (usize, usize) {
        let n = self.experiments.len().max(1);
        (record / n + 1, record % n + 1)
    }

    /// The stored precursor m/z of a data dependent scan, if any.
    pub fn precursor_mz(&self, cycle: usize, experiment: usize) -> Option<f64> {
        if experiment < 2 || self.experiments.len() < 2 {
            return None;
        }
        let stride = DDE_SLOT * (self.experiments.len() - 1);
        let at = STREAM_HEADER + (cycle - 1) * stride + (experiment - 2) * DDE_SLOT;
        f64_at(&self.dde, at).ok().filter(|v| *v > 0.0)
    }
}

/// An open `.wiff` file with its `.wiff.scan` data.
pub struct WiffFile {
    pub path: PathBuf,
    pub scan_path: PathBuf,
    pub samples: Vec<WiffSample>,
    scan: File,
}

/// The companion `.wiff.scan` of a `.wiff` path. The name's case may
/// differ from the `.wiff` file's (ProteoWizard's test data has such pairs).
pub fn scan_path_for(path: &Path) -> Option<PathBuf> {
    let direct = PathBuf::from(format!("{}.scan", path.display()));
    if direct.is_file() {
        return Some(direct);
    }
    let want = format!("{}.scan", path.file_name()?.to_string_lossy()).to_lowercase();
    let dir = path.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."));
    std::fs::read_dir(dir)
        .ok()?
        .filter_map(|e| e.ok())
        .map(|e| e.path())
        .find(|p| p.file_name().is_some_and(|n| n.to_string_lossy().to_lowercase() == want))
}

type Cfb = cfb::CompoundFile<File>;

fn read_stream(cfb: &mut Cfb, name: &str) -> io::Result<Vec<u8>> {
    let mut s = cfb.open_stream(name)?;
    let mut buf = Vec::new();
    s.read_to_end(&mut buf)?;
    Ok(buf)
}

fn children(cfb: &Cfb, storage: &str) -> Vec<String> {
    match cfb.read_storage(storage) {
        Ok(entries) => entries.map(|e| e.name().to_string()).collect(),
        Err(_) => Vec::new(),
    }
}

/// Sort `Name<n>` entries by their number.
fn numbered(names: &[String], prefix: &str) -> Vec<(usize, String)> {
    let mut v: Vec<(usize, String)> = names
        .iter()
        .filter_map(|n| n.strip_prefix(prefix).and_then(|r| r.parse().ok()).map(|i| (i, n.clone())))
        .collect();
    v.sort();
    v
}

fn read_experiments(cfb: &mut Cfb) -> io::Result<Vec<Experiment>> {
    let device = "/MethodSubtree/Method1/DeviceMethod0";
    let periods = numbered(&children(cfb, device), "Period");
    if periods.len() > 1 {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            format!("{} periods in the method; only one is supported", periods.len()),
        ));
    }
    let period = format!("{device}/Period0");
    let mut out = Vec::new();
    for (_, name) in numbered(&children(cfb, &period), "Experiment") {
        let base = format!("{period}/{name}");
        let header = read_stream(cfb, &format!("{base}/ExperimentHeader"))?;
        let ex = read_stream(cfb, &format!("{base}/ExperimentHeaderEx"))?;
        let mut ion_source = Vec::new();
        let table = format!("{base}/IonSourceParamsTable");
        for (_, p) in numbered(&children(cfb, &table), "Parameter") {
            ion_source.push(MethodParameter::parse(&read_stream(cfb, &format!("{table}/{p}/ParameterData"))?)?);
        }
        out.push(Experiment {
            kind: ExperimentKind::from_code(u32_at(&header, 176)?),
            step: u32_at(&ex, 0x38)?,
            scan_low: f64_at(&ex, 0x42)?,
            scan_high: f64_at(&ex, 0x4a)?,
            ion_source,
        });
    }
    if out.is_empty() {
        return Err(invalid("no experiments in the acquisition method"));
    }
    Ok(out)
}

fn read_calibration(cfb: &mut Cfb, sample: &str) -> io::Result<Option<TofCalibration>> {
    let cal = format!("{sample}/TOFCalibrationData");
    let tdc = format!("{sample}/TDCInfo");
    if !cfb.is_stream(&cal) || !cfb.is_stream(&tdc) {
        return Ok(None);
    }
    let c = read_stream(cfb, &cal)?;
    let t = read_stream(cfb, &tdc)?;
    Ok(Some(TofCalibration {
        a: f64_at(&c, STREAM_HEADER)?,
        b: f64_at(&c, STREAM_HEADER + 8)?,
        tdc_bin: f64_at(&t, STREAM_HEADER)?,
    }))
}

impl WiffFile {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let path = path.as_ref().to_path_buf();
        let scan_path = scan_path_for(&path)
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, format!("{}.scan not found", path.display())))?;
        let mut cfb = cfb::open(&path)?;
        let experiments = read_experiments(&mut cfb)?;
        let mut samples = Vec::new();
        for (number, name) in numbered(&children(&cfb, "/SampleSubtree"), "Sample") {
            let base = format!("/SampleSubtree/{name}");
            let idx_path = format!("{base}/Idx");
            if !cfb.is_stream(&idx_path) {
                continue;
            }
            let idx = read_stream(&mut cfb, &idx_path)?;
            let records = idx
                .get(STREAM_HEADER..)
                .unwrap_or_default()
                .chunks_exact(IDX_RECORD)
                .map(IdxRecord::parse)
                .collect::<io::Result<Vec<_>>>()?;
            let dde_path = format!("{base}/DDERealTimeData");
            let dde = if cfb.is_stream(&dde_path) { read_stream(&mut cfb, &dde_path)? } else { Vec::new() };
            let calibration = read_calibration(&mut cfb, &base)?;
            samples.push(WiffSample { number, records, experiments: experiments.clone(), calibration, dde });
        }
        if samples.len() > 1 {
            // The block offsets of later samples have not been seen with a
            // reference.
            log::warn!("{}: {} samples; only the first has been checked against a reference", path.display(), samples.len());
        }
        let scan = File::open(&scan_path)?;
        Ok(Self { path, scan_path, samples, scan })
    }

    /// Read the raw bytes of a block. A block running past the end of the
    /// `.wiff.scan` file (the last record of a run can) is cut short there.
    pub fn read_block(&mut self, record: &IdxRecord) -> io::Result<Vec<u8>> {
        let mut buf = Vec::with_capacity(record.size as usize);
        self.scan.seek(SeekFrom::Start(SCAN_FILE_HEADER + record.offset as u64))?;
        (&mut self.scan).take(record.size as u64).read_to_end(&mut buf)?;
        Ok(buf)
    }
}

/// A decoded block: the start value and the stored `(position, value)`
/// points, zeros included.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Block {
    pub start: u32,
    pub points: Vec<(u64, u32)>,
}

/// Decode a `.wiff.scan` block.
///
/// The block starts with a `u32` start value; the bin position starts at
/// that value. Then come tokens:
///
/// - `0x00..=0x7b`: a value, stored at the current position, which then
///   advances by one;
/// - `0x7c..=0x7f`: a value in the following 1 to 4 bytes (little endian),
///   then as above;
/// - `0x80..=0xfb`: advance the position by the low 7 bits;
/// - `0xfc`, `0xfd`: advance by the following `u8` or `u16`;
/// - `0xfe`: advance by the following `u16` plus 65535 times the byte after
///   it;
/// - `ff ff ff ff`: end of the block (fewer `ff` bytes when the block
///   was cut short by the end of the file).
pub fn decode_block(b: &[u8]) -> io::Result<Block> {
    let start = u32_at(b, 0)?;
    let mut pos = start as u64;
    let mut points = Vec::new();
    let mut i = 4;
    let short = || invalid("block ends inside a token");
    while i < b.len() {
        let t = b[i];
        match t {
            0x00..=0x7b => {
                points.push((pos, t as u32));
                pos += 1;
                i += 1;
            }
            0x7c..=0x7f => {
                let n = (t - 0x7b) as usize;
                let raw = b.get(i + 1..i + 1 + n).ok_or_else(short)?;
                let v = raw.iter().rev().fold(0u32, |acc, x| (acc << 8) | *x as u32);
                points.push((pos, v));
                pos += 1;
                i += 1 + n;
            }
            0x80..=0xfb => {
                pos += (t & 0x7f) as u64;
                i += 1;
            }
            0xfc => {
                pos += *b.get(i + 1).ok_or_else(short)? as u64;
                i += 2;
            }
            0xfd => {
                pos += u16_at(b, i + 1).map_err(|_| short())? as u64;
                i += 3;
            }
            0xfe => {
                let lo = u16_at(b, i + 1).map_err(|_| short())? as u64;
                let hi = *b.get(i + 3).ok_or_else(short)? as u64;
                pos += lo + hi * 0xffff;
                i += 4;
            }
            0xff => {
                // the end marker; a block cut short by the end of the file
                // can keep fewer than four of its bytes
                if b.get(i..i + 4) == Some(&[0xff; 4]) || b[i..].iter().all(|x| *x == 0xff) {
                    break;
                }
                return Err(invalid(format!("unknown token 0xff at {i}")));
            }
        }
    }
    Ok(Block { start, points })
}

impl Block {
    /// Whether the block holds any non-zero value.
    pub fn has_signal(&self) -> bool {
        self.points.iter().any(|(_, v)| *v > 0)
    }

    /// The profile points as the vendor library reports them: the non-zero
    /// values, with a zero added after each run of adjacent bins and before
    /// the next run, but not before the first or after the last.
    pub fn profile(&self) -> Vec<(u64, u32)> {
        let nz: Vec<(u64, u32)> = self.points.iter().copied().filter(|(_, v)| *v > 0).collect();
        let mut out = Vec::with_capacity(nz.len() * 2);
        for (j, &(p, v)) in nz.iter().enumerate() {
            if j > 0 {
                let q = nz[j - 1].0;
                if p > q + 1 {
                    out.push((q + 1, 0));
                    if p - 1 > q + 1 {
                        out.push((p - 1, 0));
                    }
                }
            }
            out.push((p, v));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decode_tokens() {
        // start 10; value 0 at 10, value 2 at 11; skip 5 -> 17; 7c: value
        // 133 at 17; skip by u16 0x0102 = 258 -> 276; values 3, 4; fe: skip
        // 0x0001 + 1 * 65535 -> 65814; value 1; end
        let mut b = 10u32.to_le_bytes().to_vec();
        b.extend([0x00, 0x02, 0x85, 0x7c, 0x85, 0xfd, 0x02, 0x01, 0x03, 0x04, 0xfe, 0x01, 0x00, 0x01, 0x01]);
        b.extend([0xff; 4]);
        b.extend([0x05, 0x06]);
        let blk = decode_block(&b).unwrap();
        assert_eq!(blk.start, 10);
        assert_eq!(blk.points, vec![(10, 0), (11, 2), (17, 133), (276, 3), (277, 4), (65814, 1)]);
    }

    #[test]
    fn multi_byte_values() {
        let mut b = 0u32.to_le_bytes().to_vec();
        b.extend([0x7d, 0x34, 0x12, 0x7f, 0x78, 0x56, 0x34, 0x12]);
        let blk = decode_block(&b).unwrap();
        assert_eq!(blk.points, vec![(0, 0x1234), (1, 0x12345678)]);
    }

    #[test]
    fn truncated_token_is_an_error() {
        let mut b = 0u32.to_le_bytes().to_vec();
        b.extend([0xfd, 0x01]);
        assert!(decode_block(&b).is_err());
    }

    #[test]
    fn profile_padding() {
        let blk = Block { start: 0, points: vec![(0, 0), (1, 2), (264, 2), (265, 2), (268, 0), (270, 5), (272, 1)] };
        assert_eq!(
            blk.profile(),
            vec![(1, 2), (2, 0), (263, 0), (264, 2), (265, 2), (266, 0), (269, 0), (270, 5), (271, 0), (272, 1)]
        );
        assert!(blk.has_signal());
    }

    #[test]
    fn calibration() {
        // QSTAR Elite file 201208-378803.wiff, first point of cycle 1
        let cal = TofCalibration { a: 0.0003605687166482515, b: -3.237450538421399, tdc_bin: 0.1315789520740509 };
        let mz = cal.mz(434650, 4, 434651);
        assert!((mz - 425.29028610567383).abs() / mz < 1e-8, "{mz}");
    }
}
