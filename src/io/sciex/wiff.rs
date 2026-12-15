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
const LEGACY_FILE_HEADER: u64 = 20;
const LEGACY_SAMPLE_HEADER: u64 = 24;
const LEGACY_DATA_START: u64 = LEGACY_FILE_HEADER + LEGACY_SAMPLE_HEADER;
/// TOF and compact Analyst MRM block payloads start four bytes into the block.
const SCAN_FILE_HEADER: u64 = LEGACY_DATA_START + 4;
/// Size of one precursor slot in `DDERealTimeData`.
const DDE_SLOT: usize = 32;

/// One record of `SampleSubtree/Sample<n>/Idx`: where a scan's block is
/// in the `.wiff.scan` file and its summary values.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IdxRecord {
    /// Offset of the block, counted from the end of the `.wiff.scan` header.
    pub offset: u64,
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
            offset: u64::from(u32_at(b, 0x00)?),
            size: u32_at(b, 0x04)?,
            time_ms: f64_at(b, 0x08)?,
            tic: f64_at(b, 0x12)?,
            base_peak_intensity: f64_at(b, 0x1a)?,
        })
    }
}

/// The kind of an experiment, from the `u16` at `ExperimentHeader` offset
/// 122 (the same on the QSTAR, TripleTOF 5600 and 6600 and ZenoTOF 7600).
///
/// Only the values seen with a reference are named; others are kept as
/// [`ExperimentKind::Other`] and their scans are skipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ExperimentKind {
    /// TOF MS scan (value 8).
    TofMs,
    /// TOF product ion scan (value 9).
    TofProductIon,
    QuadrupoleProductIon,
    SelectedIonMonitoring,
    MultipleReactionMonitoring,
    Other(u32),
}

impl ExperimentKind {
    fn from_code(v: u32) -> Self {
        match v {
            1 => Self::SelectedIonMonitoring,
            8 => Self::TofMs,
            9 => Self::TofProductIon,
            v => Self::Other(v),
        }
    }

    pub fn ms_level(&self) -> Option<u8> {
        match self {
            Self::TofMs => Some(1),
            Self::TofProductIon | Self::QuadrupoleProductIon => Some(2),
            Self::SelectedIonMonitoring | Self::MultipleReactionMonitoring | Self::Other(_) => None,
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

/// The named parameters in a stream that packs them like `ParameterData`
/// (`u16` byte length, UTF-16 name, `f32` start, `f32` stop) between other
/// fields (`MassRangeEx`). Names are taken to be short upper case ASCII.
fn scan_parameters(b: &[u8]) -> Vec<MethodParameter> {
    let mut out = Vec::new();
    let mut i = STREAM_HEADER;
    while i + 4 <= b.len() {
        let n = u16::from_le_bytes([b[i], b[i + 1]]) as usize;
        if (2..=16).contains(&n) && n.is_multiple_of(2) && i + 2 + n + 8 <= b.len() {
            let raw = &b[i + 2..i + 2 + n];
            let ok = raw.chunks_exact(2).all(|c| c[1] == 0 && (c[0].is_ascii_uppercase() || c[0].is_ascii_digit()))
                && raw[0].is_ascii_uppercase();
            if ok {
                let name: String = raw.chunks_exact(2).map(|c| c[0] as char).collect();
                let start = f32::from_le_bytes(b[i + 2 + n..i + 6 + n].try_into().unwrap());
                let stop = f32::from_le_bytes(b[i + 6 + n..i + 10 + n].try_into().unwrap());
                out.push(MethodParameter { name, start, stop });
                i += 2 + n + 8;
                continue;
            }
        }
        i += 1;
    }
    out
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
    /// Compound dependent parameters (`DP`, `CE`, ...) of the first mass
    /// range.
    pub parameters: Vec<MethodParameter>,
    /// The `u16` at `ExperimentHeader` offset 58, which follows the
    /// isolation width of data dependent product ion scans (see
    /// [`Experiment::isolation_half_width`]).
    pub isolation_code: u16,
}

impl Experiment {
    /// The isolation half width of a data dependent product ion scan. Only
    /// the two values seen with a reference are mapped: 0 gives 1 (QSTAR
    /// Elite, TripleTOF 5600) and 1 gives 0.5 (TripleTOF 6600, ZenoTOF 7600).
    pub fn isolation_half_width(&self) -> Option<f64> {
        match self.isolation_code {
            0 => Some(1.0),
            1 => Some(0.5),
            _ => None,
        }
    }

    /// The collision energy, if the method sets one (0 means none, as with
    /// rolling collision energy, whose values are not decoded).
    pub fn collision_energy(&self) -> Option<f32> {
        self.parameters.iter().find(|p| p.name == "CE").map(|p| p.start.abs()).filter(|v| *v > 0.0)
    }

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
    pub(super) wiff2: Option<super::wiff2::SampleInfo>,
    /// 1-based sample number, as used in native ids.
    pub number: usize,
    pub records: Vec<IdxRecord>,
    pub experiments: Vec<Experiment>,
    /// The sample's first calibration pair; see [`WiffSample::calibration_for`].
    pub calibration: Option<TofCalibration>,
    /// SWATH isolation windows `(low, high)`, for experiments 2 onwards.
    pub swath_windows: Vec<(f64, f64)>,
    /// `TOFCalibrationData`, for the per scan calibration table.
    calibration_table: Vec<u8>,
    /// `DDERealTimeData`: per cycle, one precursor slot for every experiment
    /// after the first.
    dde: Vec<u8>,
}

impl WiffSample {
    pub(super) fn from_wiff2(
        number: usize, records: Vec<IdxRecord>, experiments: Vec<Experiment>, wiff2: super::wiff2::SampleInfo,
    ) -> Self {
        Self {
            number,
            records,
            experiments,
            calibration: wiff2.scans.first().map(|scan| scan.calibration),
            swath_windows: Vec::new(),
            calibration_table: Vec::new(),
            dde: Vec::new(),
            wiff2: Some(wiff2),
        }
    }

    /// Cycle (1-based) and experiment (1-based) of an `Idx` record.
    pub fn cycle_experiment(&self, record: usize) -> (usize, usize) {
        if let Some(scan) = self.wiff2.as_ref().and_then(|sample| sample.scans.get(record)) {
            return (scan.cycle, scan.experiment);
        }
        let n = self.experiments.len().max(1);
        (record / n + 1, record % n + 1)
    }

    /// The calibration of an `Idx` record. `TOFCalibrationData` holds, after
    /// its first pair, a `u32` 0 and a `u32` record count, then one 20 byte
    /// entry per `Idx` record (`f64` A, `f64` B, `u32`); entries of scans
    /// that were not acquired hold leftover bytes. Without such a table (the
    /// QSTAR stores only the first pair) the first pair applies to all.
    pub fn calibration_for(&self, record: usize) -> Option<TofCalibration> {
        if let Some(sample) = &self.wiff2 {
            return sample.scans.get(record).map(|scan| scan.calibration);
        }
        let base = self.calibration?;
        let t = &self.calibration_table;
        let count = u32_at(t, STREAM_HEADER + 20).ok()? as usize;
        if count == self.records.len() {
            let at = STREAM_HEADER + 24 + 20 * record;
            if let (Ok(a), Ok(b)) = (f64_at(t, at), f64_at(t, at + 8)) {
                return Some(TofCalibration { a, b, ..base });
            }
        }
        Some(base)
    }

    /// The SWATH isolation window `(low, high)` of an experiment, if any.
    pub fn swath_window(&self, experiment: usize) -> Option<(f64, f64)> {
        experiment.checked_sub(2).and_then(|k| self.swath_windows.get(k).copied())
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
    /// The length of the `.wiff.scan` file in bytes.
    pub scan_len: u64,
    scan: File,
    pub(super) is_wiff2: bool,
}

/// The companion `.wiff.scan` of a `.wiff` path. The name's case may
/// differ from the `.wiff` file's (ProteoWizard's test data has such pairs).
pub fn scan_path_for(path: &Path) -> Option<PathBuf> {
    let wiff_path;
    let path = if super::wiff2::has_extension(path) {
        wiff_path = path.with_extension("wiff");
        &wiff_path
    } else {
        path
    };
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
        let mut parameters = Vec::new();
        let range_ex = format!("{base}/MassRangeEx/MassRangeEx");
        if cfb.is_stream(&range_ex) {
            parameters = scan_parameters(&read_stream(cfb, &range_ex)?);
        }
        if parameters.is_empty() {
            let table = format!("{base}/MassRange0/CompoundDepParams");
            for (_, p) in numbered(&children(cfb, &table), "Parameter") {
                parameters.push(MethodParameter::parse(&read_stream(cfb, &format!("{table}/{p}/ParameterData"))?)?);
            }
        }
        out.push(Experiment {
            parameters,
            isolation_code: u16_at(&header, 58)?,
            kind: ExperimentKind::from_code(u16_at(&header, 122)? as u32),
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

/// The isolation windows of a SWATH method (`DeviceMethod0/SWATHMethod`):
/// a `u16` count at 38, then 20 byte entries (`f64` low, `f64` high, `u32`)
/// from 40, one per product ion experiment in order. Methods that are not
/// SWATH have a stream of at most 40 bytes, or a count of 0.
fn read_swath_windows(cfb: &mut Cfb) -> io::Result<Vec<(f64, f64)>> {
    let path = "/MethodSubtree/Method1/DeviceMethod0/SWATHMethod";
    if !cfb.is_stream(path) {
        return Ok(Vec::new());
    }
    let b = read_stream(cfb, path)?;
    if b.len() < 40 {
        return Ok(Vec::new());
    }
    let n = u16::from_le_bytes([b[38], b[39]]) as usize;
    (0..n).map(|k| Ok((f64_at(&b, 40 + 20 * k)?, f64_at(&b, 48 + 20 * k)?))).collect()
}

fn read_calibration(cfb: &mut Cfb, sample: &str) -> io::Result<(Option<TofCalibration>, Vec<u8>)> {
    let cal = format!("{sample}/TOFCalibrationData");
    let tdc = format!("{sample}/TDCInfo");
    if !cfb.is_stream(&cal) || !cfb.is_stream(&tdc) {
        return Ok((None, Vec::new()));
    }
    let c = read_stream(cfb, &cal)?;
    let t = read_stream(cfb, &tdc)?;
    let first = TofCalibration {
        a: f64_at(&c, STREAM_HEADER)?,
        b: f64_at(&c, STREAM_HEADER + 8)?,
        tdc_bin: f64_at(&t, STREAM_HEADER)?,
    };
    Ok((Some(first), c))
}

impl WiffFile {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let path = path.as_ref().to_path_buf();
        let scan_path = scan_path_for(&path)
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, format!("{}.scan not found", path.display())))?;
        let mut scan = File::open(&scan_path)?;
        let scan_len = scan.metadata()?.len();
        let is_wiff2 = super::wiff2::has_extension(&path);
        if is_wiff2 {
            let samples = super::wiff2::read_samples(&path, scan_len)?;
            return Ok(Self { path, scan_path, samples, scan_len, scan, is_wiff2 });
        }
        let mut cfb = cfb::open(&path)?;
        let experiments = read_experiments(&mut cfb)?;
        let swath_windows = read_swath_windows(&mut cfb)?;
        let mut samples = Vec::new();
        let mut sample_header = LEGACY_FILE_HEADER;
        let sample_dirs = numbered(&children(&cfb, "/SampleSubtree"), "Sample");
        let multiple = sample_dirs.len() > 1;
        for (number, name) in sample_dirs {
            let base = format!("/SampleSubtree/{name}");
            let idx_path = format!("{base}/Idx");
            let data_start = sample_header.checked_add(LEGACY_SAMPLE_HEADER)
                .ok_or_else(|| invalid("legacy WIFF sample offset overflow"))?;
            if multiple {
                let mut header = [0; 12];
                scan.seek(SeekFrom::Start(sample_header))?;
                scan.read_exact(&mut header)?;
                if header[..4] != [0x11; 4] || u32_at(&header, 8)? as usize != number {
                    return Err(invalid(format!("invalid legacy WIFF scan block for sample {number}")));
                }
            }
            if !cfb.is_stream(&idx_path) {
                sample_header = data_start;
                continue;
            }
            let idx = read_stream(&mut cfb, &idx_path)?;
            let mut records = idx
                .get(STREAM_HEADER..)
                .unwrap_or_default()
                .chunks_exact(IDX_RECORD)
                .map(IdxRecord::parse)
                .collect::<io::Result<Vec<_>>>()?;
            let data_size = records.iter().filter(|record| record.size > 0)
                .map(|record| record.offset + u64::from(record.size)).max().unwrap_or_default();
            sample_header = data_start.checked_add(data_size)
                .ok_or_else(|| invalid("legacy WIFF sample offset overflow"))?;
            for record in &mut records {
                record.offset = record.offset.checked_add(data_start - LEGACY_DATA_START)
                    .ok_or_else(|| invalid("legacy WIFF scan offset overflow"))?;
            }
            let dde_path = format!("{base}/DDERealTimeData");
            let dde = if cfb.is_stream(&dde_path) { read_stream(&mut cfb, &dde_path)? } else { Vec::new() };
            let (calibration, calibration_table) = read_calibration(&mut cfb, &base)?;
            samples.push(WiffSample {
                number,
                records,
                experiments: experiments.clone(),
                calibration,
                swath_windows: swath_windows.clone(),
                calibration_table,
                dde,
                wiff2: None,
            });
        }
        Ok(Self { path, scan_path, samples, scan_len, scan, is_wiff2 })
    }

    fn block_offset(&self, record: &IdxRecord) -> u64 {
        let header = if self.is_wiff2 { super::wiff2::SCAN_HEADER } else { SCAN_FILE_HEADER };
        header.saturating_add(record.offset)
    }

    /// Whether a record's block starts inside the `.wiff.scan` file.
    pub fn in_scan_file(&self, record: &IdxRecord) -> bool {
        self.block_offset(record) < self.scan_len
    }

    /// Read the raw bytes of a block. A block running past the end of the
    /// `.wiff.scan` file (the last record of a run can) is cut short there.
    pub fn read_block(&mut self, record: &IdxRecord) -> io::Result<Vec<u8>> {
        self.read_block_at(record, self.block_offset(record))
    }

    pub(super) fn read_legacy_targeted_block(
        &mut self, record: &IdxRecord, compact: bool,
    ) -> io::Result<Vec<u8>> {
        let start = if compact { SCAN_FILE_HEADER } else { LEGACY_DATA_START };
        self.read_block_at(record, start + record.offset)
    }

    fn read_block_at(&mut self, record: &IdxRecord, offset: u64) -> io::Result<Vec<u8>> {
        let mut buf = Vec::with_capacity(record.size as usize);
        self.scan.seek(SeekFrom::Start(offset))?;
        (&mut self.scan).take(record.size as u64).read_to_end(&mut buf)?;
        Ok(buf)
    }

    pub(super) fn read_tof_block(&mut self, record: &IdxRecord) -> io::Result<Block> {
        let bytes = self.read_block(record)?;
        let payload = if self.is_wiff2 { super::wiff2::tof_payload(&bytes)? } else { &bytes };
        decode_block(payload)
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
/// - `0x7c`, `0x7d`, `0x7e`: a value in the following 1, 2 or 4 bytes
///   (little endian), then as above (`0x7f` has not been seen);
/// - `0x80..=0xfb`: advance the position by the low 7 bits;
/// - `0xfc`, `0xfd`: advance by the following `u8` or `u16`;
/// - `0xfe`: advance by the following `u32`;
/// - `0xff`: end of the block (`ff ff ff ff`, or fewer `ff` bytes; on the
///   ZenoTOF the stored block size runs on past it into the next block's
///   preamble).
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
            0x7f => return Err(invalid(format!("value token 0x7f at {i} has not been seen; its width is unknown"))),
            0x7c..=0x7e => {
                let n = match t {
                    0x7c => 1,
                    0x7d => 2,
                    _ => 4,
                };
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
                pos += u32_at(b, i + 1).map_err(|_| short())? as u64;
                i += 5;
            }
            // the end marker (`ff ff ff ff`, fewer `ff` bytes when the block
            // was cut short by the end of the file); on the ZenoTOF the
            // block size runs on into the next block's preamble
            0xff => break,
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
    fn wiff2_reads_past_four_gibibytes() {
        use std::io::Write;
        let mut scan = tempfile::tempfile().unwrap();
        let offset = 1u64 << 32;
        let start = super::super::wiff2::SCAN_HEADER + offset;
        scan.seek(SeekFrom::Start(start)).unwrap();
        scan.write_all(&[1, 2, 3, 4]).unwrap();
        let mut file = WiffFile {
            path: PathBuf::new(),
            scan_path: PathBuf::new(),
            samples: Vec::new(),
            scan_len: start + 4,
            scan,
            is_wiff2: true,
        };
        let record = IdxRecord { offset, size: 4, time_ms: 0.0, tic: 0.0, base_peak_intensity: 0.0 };
        assert_eq!(file.read_block(&record).unwrap(), [1, 2, 3, 4]);
    }

    #[test]
    fn decode_tokens() {
        // start 10; value 0 at 10, value 2 at 11; skip 5 -> 17; 7c: value
        // 133 at 17; skip by u16 0x0102 = 258 -> 276; values 3, 4; fe: skip
        // 0x00010001 = 65537 -> 65815; value 1; end
        let mut b = 10u32.to_le_bytes().to_vec();
        b.extend([0x00, 0x02, 0x85, 0x7c, 0x85, 0xfd, 0x02, 0x01, 0x03, 0x04, 0xfe, 0x01, 0x00, 0x01, 0x00, 0x01]);
        b.extend([0xff; 4]);
        b.extend([0x05, 0x06]);
        let blk = decode_block(&b).unwrap();
        assert_eq!(blk.start, 10);
        assert_eq!(blk.points, vec![(10, 0), (11, 2), (17, 133), (276, 3), (277, 4), (65815, 1)]);
    }

    #[test]
    fn long_skip() {
        // fe 0b 11 02 00: 0x0002110b = 135435, checked against the vendor
        // library on QSTAR, TripleTOF 6600 and ZenoTOF 7600 files
        let mut b = 0u32.to_le_bytes().to_vec();
        b.extend([0x01, 0xfe, 0x0b, 0x11, 0x02, 0x00, 0x01]);
        let blk = decode_block(&b).unwrap();
        assert_eq!(blk.points, vec![(0, 1), (135436, 1)]);
    }

    #[test]
    fn multi_byte_values() {
        let mut b = 0u32.to_le_bytes().to_vec();
        // 7e a6 00 01 00: 65702, from a TripleTOF 6600 file
        b.extend([0x7d, 0x34, 0x12, 0x7e, 0xa6, 0x00, 0x01, 0x00, 0x05]);
        let blk = decode_block(&b).unwrap();
        assert_eq!(blk.points, vec![(0, 0x1234), (1, 65702), (2, 5)]);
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

    #[test]
    fn mass_range_parameters() {
        // a stream header, filler, then "DP" 100..100 and "CE" 8..8 as in a
        // TripleTOF 5600 MassRangeEx stream
        let mut b = vec![0u8; STREAM_HEADER + 6];
        for (name, v) in [("DP", 100f32), ("CE", 8f32)] {
            b.extend((2 * name.len() as u16).to_le_bytes());
            for c in name.bytes() {
                b.extend([c, 0]);
            }
            b.extend(v.to_le_bytes());
            b.extend(v.to_le_bytes());
            b.extend([0, 0]);
        }
        let p = scan_parameters(&b);
        assert_eq!(p.iter().map(|p| (p.name.as_str(), p.start)).collect::<Vec<_>>(), vec![("DP", 100.0), ("CE", 8.0)]);
    }
}
