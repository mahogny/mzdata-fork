//! Low level access to Shimadzu LabSolutions `.lcd` files.
//!
//! An `.lcd` file is an OLE2 compound file. The mass spectrometer data lives
//! in one storage per instrument family:
//!
//! - `QTFL RawData`: LCMS-9030 and similar Q-TOF instruments, see [`QtofData`].
//! - `TLM Raw Data`: LCMS-8030/8040/8050/8060 triple quadrupoles, see
//!   [`TlmData`].
//!
//! Several parameter streams are schema-less protocol buffer messages; they
//! are read with the small decoder in this module ([`pb_fields`]).
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use flate2::read::ZlibDecoder;

pub(crate) fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Stream holding the Q-TOF centroid index.
pub const QTOF_CENTROID_INDEX: &str = "/QTFL RawData/Centroid Index";
/// Stream holding the triple quadrupole scan records.
pub const TLM_RAW_DATA: &str = "/TLM Raw Data/MS Raw Data";

/// An open `.lcd` compound file.
pub struct LcdFile {
    path: Option<PathBuf>,
    cf: cfb::CompoundFile<File>,
}

impl LcdFile {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let path = path.as_ref();
        let cf = cfb::open(path)?;
        Ok(Self { path: Some(path.to_path_buf()), cf })
    }

    pub fn from_file(file: File) -> io::Result<Self> {
        let cf = cfb::CompoundFile::open(file)?;
        Ok(Self { path: None, cf })
    }

    pub fn path(&self) -> Option<&Path> {
        self.path.as_deref()
    }

    pub fn has_stream(&self, name: &str) -> bool {
        self.cf.is_stream(name)
    }

    pub fn stream_len(&self, name: &str) -> Option<u64> {
        self.cf.entry(name).ok().map(|e| e.len())
    }

    /// The whole content of a stream.
    pub fn read_stream(&mut self, name: &str) -> io::Result<Vec<u8>> {
        let mut s = self.cf.open_stream(name)?;
        let mut buf = Vec::new();
        s.read_to_end(&mut buf)?;
        Ok(buf)
    }

    /// `len` bytes of a stream from `offset`.
    pub fn read_range(&mut self, name: &str, offset: u64, len: usize) -> io::Result<Vec<u8>> {
        let mut s = self.cf.open_stream(name)?;
        s.seek(SeekFrom::Start(offset))?;
        let mut buf = vec![0u8; len];
        s.read_exact(&mut buf)?;
        Ok(buf)
    }
}

fn u32_at(b: &[u8], o: usize) -> io::Result<u32> {
    b.get(o..o + 4)
        .map(|s| u32::from_le_bytes(s.try_into().unwrap()))
        .ok_or_else(|| invalid("truncated record"))
}

fn i32_at(b: &[u8], o: usize) -> io::Result<i32> {
    u32_at(b, o).map(|v| v as i32)
}

fn u64_at(b: &[u8], o: usize) -> io::Result<u64> {
    b.get(o..o + 8)
        .map(|s| u64::from_le_bytes(s.try_into().unwrap()))
        .ok_or_else(|| invalid("truncated record"))
}

// ---------------------------------------------------------------------------
// Protocol buffer wire format, without a schema

/// A protocol buffer field value.
#[derive(Debug, Clone, Copy)]
pub enum PbValue<'a> {
    Varint(u64),
    Fixed64(u64),
    Fixed32(u32),
    Bytes(&'a [u8]),
}

impl<'a> PbValue<'a> {
    /// A varint as a two's complement signed integer.
    pub fn as_i64(&self) -> Option<i64> {
        match self {
            Self::Varint(v) => Some(*v as i64),
            _ => None,
        }
    }

    pub fn as_f64(&self) -> Option<f64> {
        match self {
            Self::Fixed64(v) => Some(f64::from_bits(*v)),
            _ => None,
        }
    }

    pub fn as_bytes(&self) -> Option<&'a [u8]> {
        match self {
            Self::Bytes(b) => Some(b),
            _ => None,
        }
    }

    /// A length delimited value decoded as a nested message.
    pub fn as_message(&self) -> Option<Vec<PbField<'a>>> {
        self.as_bytes().and_then(|b| pb_fields(b).ok())
    }
}

#[derive(Debug, Clone, Copy)]
pub struct PbField<'a> {
    pub number: u64,
    pub value: PbValue<'a>,
}

fn varint(b: &[u8], pos: &mut usize) -> io::Result<u64> {
    let mut v = 0u64;
    let mut shift = 0;
    loop {
        let c = *b.get(*pos).ok_or_else(|| invalid("truncated varint"))?;
        *pos += 1;
        if shift < 64 {
            v |= ((c & 0x7f) as u64) << shift;
        }
        shift += 7;
        if c < 0x80 {
            return Ok(v);
        }
        if shift > 70 {
            return Err(invalid("overlong varint"));
        }
    }
}

/// Decode a buffer as a sequence of protocol buffer fields.
pub fn pb_fields(b: &[u8]) -> io::Result<Vec<PbField<'_>>> {
    let mut pos = 0;
    let mut out = Vec::new();
    while pos < b.len() {
        let key = varint(b, &mut pos)?;
        let number = key >> 3;
        if number == 0 {
            return Err(invalid("protocol buffer field number 0"));
        }
        let value = match key & 7 {
            0 => PbValue::Varint(varint(b, &mut pos)?),
            1 => {
                let v = u64_at(b, pos)?;
                pos += 8;
                PbValue::Fixed64(v)
            }
            2 => {
                let n = varint(b, &mut pos)? as usize;
                let s = b.get(pos..pos.checked_add(n).ok_or_else(|| invalid("bad length"))?);
                let s = s.ok_or_else(|| invalid("truncated length delimited field"))?;
                pos += n;
                PbValue::Bytes(s)
            }
            5 => {
                let v = u32_at(b, pos)?;
                pos += 4;
                PbValue::Fixed32(v)
            }
            w => return Err(invalid(format!("unsupported protocol buffer wire type {w}"))),
        };
        out.push(PbField { number, value });
    }
    Ok(out)
}

/// The first value of field `n`.
pub fn pb_first<'a>(fields: &[PbField<'a>], n: u64) -> Option<PbValue<'a>> {
    fields.iter().find(|f| f.number == n).map(|f| f.value)
}

/// All values of field `n`, in order.
pub fn pb_all<'a, 'b>(fields: &'b [PbField<'a>], n: u64) -> impl Iterator<Item = PbValue<'a>> + 'b {
    fields.iter().filter(move |f| f.number == n).map(|f| f.value)
}

fn pb_i64(fields: &[PbField<'_>], n: u64) -> Option<i64> {
    pb_first(fields, n).and_then(|v| v.as_i64())
}

fn pb_msg<'a>(fields: &[PbField<'a>], n: u64) -> Option<Vec<PbField<'a>>> {
    pb_first(fields, n).and_then(|v| v.as_message())
}

// ---------------------------------------------------------------------------
// Q-TOF

/// One acquisition event (a line of the MS method) of a Q-TOF run.
#[derive(Debug, Clone)]
pub struct QtofEvent {
    pub ms_level: u8,
    pub positive: bool,
    /// Stored intensities are divided by this to give detector counts.
    pub intensity_divisor: f64,
    pub scan_low: f64,
    pub scan_high: f64,
}

/// A time of flight calibration, `t = a sqrt(m/z) + b`.
#[derive(Debug, Clone, Copy)]
pub struct TofCalibration {
    pub a: f64,
    pub b: f64,
}

impl TofCalibration {
    /// The least squares line of flight time on the square root of m/z
    /// through the calibrant points `(m/z, t)`.
    pub fn fit(points: &[(f64, f64)]) -> Option<Self> {
        if points.len() < 2 {
            return None;
        }
        let n = points.len() as f64;
        let (mut sx, mut sy, mut sxx, mut sxy) = (0.0, 0.0, 0.0, 0.0);
        for (m, t) in points {
            let x = m.sqrt();
            sx += x;
            sy += t;
            sxx += x * x;
            sxy += x * t;
        }
        let a = (n * sxy - sx * sy) / (n * sxx - sx * sx);
        let b = (sy - a * sx) / n;
        (a.is_finite() && b.is_finite() && a != 0.0).then_some(Self { a, b })
    }

    pub fn mz(&self, t: f64) -> f64 {
        let r = (t - self.b) / self.a;
        r * r
    }
}

/// A post acquisition mass correction, applied to the stored flight time
/// value as `x scale + offset`.
#[derive(Debug, Clone, Copy)]
pub struct MassCorrection {
    pub offset: f64,
    pub scale: f64,
}

/// A scan in the centroid or profile index.
#[derive(Debug, Clone, Copy)]
pub struct QtofRecord {
    pub offset: u64,
    /// 1-based acquisition event.
    pub event: u32,
}

/// The 64 byte header of a centroid or profile record.
#[derive(Debug, Clone, Copy)]
pub struct QtofHeader(pub [u32; 16]);

impl QtofHeader {
    fn parse(b: &[u8]) -> io::Result<Self> {
        let mut w = [0u32; 16];
        for (k, v) in w.iter_mut().enumerate() {
            *v = u32_at(b, 4 * k)?;
        }
        Ok(Self(w))
    }

    pub fn base_peak(&self) -> u32 {
        self.0[4]
    }

    pub fn payload_len(&self) -> usize {
        self.0[6] as usize
    }

    pub fn calibration_subset(&self) -> usize {
        (self.0[8] & 0xffff) as usize
    }

    pub fn value_width(&self) -> u32 {
        self.0[9] & 0xff
    }

    /// First sample of the profile, in units of 512 samples.
    pub fn first_block(&self) -> u32 {
        self.0[12]
    }

    pub fn last_block(&self) -> u32 {
        self.0[13]
    }
}

/// A DDA precursor as the instrument recorded it.
#[derive(Debug, Clone, Copy)]
pub struct QtofPrecursor {
    pub mz: f64,
    pub intensity: f64,
}

/// The `QTFL RawData` storage of a Q-TOF run.
///
/// Peak positions are stored as unsigned 64 bit flight times, in units of
/// $10^{-12}$ of the calibration's time unit; a profile point is a digitizer
/// sample, 32.32 fixed point in the same unit. The m/z of a time comes from
/// the calibrant table in `LCMSQTOF Tuning/TOF Calibration Table`, after the
/// optional mass correction in `Mass Data Load Format/Mass Correction Cache`.
#[derive(Debug, Clone)]
pub struct QtofData {
    pub events: Vec<QtofEvent>,
    /// Calibrations for positive (0) and negative (1) ions, one per stored
    /// subset.
    pub calibrations: [Vec<TofCalibration>; 2],
    pub corrections: [Option<MassCorrection>; 2],
    /// The calibration subset named by the acquisition parameters, when
    /// present; otherwise each record names its own.
    pub calibration_subset: Option<usize>,
    pub centroid_index: Vec<QtofRecord>,
    pub profile_index: Vec<QtofRecord>,
    retention_ms: HashMap<u32, u32>,
    precursors: HashMap<u32, QtofPrecursor>,
}

const QTOF_CENTROID_DATA: &str = "/QTFL RawData/Centroid Data";
const QTOF_PROFILE_INDEX: &str = "/QTFL RawData/Profile Index";
const QTOF_PROFILE_DATA: &str = "/QTFL RawData/Profile Data";

fn read_index(b: &[u8]) -> io::Result<Vec<QtofRecord>> {
    b.chunks_exact(24)
        .map(|r| Ok(QtofRecord { offset: u32_at(r, 0)? as u64, event: u32_at(r, 20)? }))
        .collect()
}

impl QtofData {
    pub fn read(lcd: &mut LcdFile) -> io::Result<Self> {
        let params = lcd.read_stream("/QTFL RawData/Mass Parameters")?;
        let params = pb_fields(params.get(64..).ok_or_else(|| invalid("short Mass Parameters"))?)?;
        let mut events = Vec::new();
        for ev in pb_msg(&params, 120).iter().flat_map(|m| pb_all(m, 10).collect::<Vec<_>>()) {
            let ev = ev.as_message().ok_or_else(|| invalid("bad event parameters"))?;
            let divisor = match pb_i64(&ev, 140) {
                Some(v) if v > 0 => v as f64 / 100.0,
                _ => {
                    log::warn!("Shimadzu event without an intensity scale; using 1");
                    1.0
                }
            };
            events.push(QtofEvent {
                ms_level: pb_i64(&ev, 30).unwrap_or(1).clamp(1, 255) as u8,
                positive: pb_i64(&ev, 20) == Some(1),
                intensity_divisor: divisor,
                scan_low: pb_i64(&ev, 80).unwrap_or(0) as f64 / 1e9,
                scan_high: pb_i64(&ev, 90).unwrap_or(0) as f64 / 1e9,
            });
        }
        if events.is_empty() {
            return Err(invalid("no acquisition events in Mass Parameters"));
        }
        let calibration_subset = pb_msg(&params, 90).and_then(|m| pb_i64(&m, 110)).map(|v| v as usize);

        let table = lcd.read_stream("/LCMSQTOF Tuning/TOF Calibration Table")?;
        let table = pb_fields(&table)?;
        let mut calibrations: [Vec<TofCalibration>; 2] = [Vec::new(), Vec::new()];
        for (k, group) in [10u64, 20].into_iter().enumerate() {
            for subset in pb_all(&table, group) {
                let subset = subset.as_message().ok_or_else(|| invalid("bad calibration table"))?;
                let mut points = Vec::new();
                for p in pb_all(&subset, 20) {
                    let p = p.as_message().ok_or_else(|| invalid("bad calibration point"))?;
                    if let (Some(m), Some(t)) = (pb_i64(&p, 10), pb_i64(&p, 20)) {
                        points.push((m as f64 / 1e9, t as f64 / 1e12));
                    }
                }
                calibrations[k].push(
                    TofCalibration::fit(&points).ok_or_else(|| invalid("degenerate calibration table"))?,
                );
            }
        }

        let mut corrections = [None, None];
        let cache = "/Mass Data Load Format/Mass Correction Cache";
        if lcd.has_stream(cache) {
            let b = lcd.read_stream(cache)?;
            let f = pb_fields(&b)?;
            if let Some(c) = pb_msg(&f, 30) {
                for (k, group) in [10u64, 20].into_iter().enumerate() {
                    let coef = pb_msg(&c, group).and_then(|g| pb_msg(&g, 10));
                    if let Some(coef) = coef {
                        let offset = pb_first(&coef, 10).and_then(|v| v.as_f64());
                        let scale = pb_first(&coef, 20).and_then(|v| v.as_f64());
                        if let (Some(offset), Some(scale)) = (offset, scale) {
                            corrections[k] = Some(MassCorrection { offset, scale });
                        }
                    }
                }
            }
        }

        let centroid_index = read_index(&lcd.read_stream(QTOF_CENTROID_INDEX)?)?;
        let profile_index = if lcd.has_stream(QTOF_PROFILE_INDEX) && lcd.has_stream(QTOF_PROFILE_DATA) {
            read_index(&lcd.read_stream(QTOF_PROFILE_INDEX)?)?
        } else {
            Vec::new()
        };

        let mut retention_ms = HashMap::new();
        let rt = "/QTFL RawData/Retention Time";
        if lcd.has_stream(rt) {
            for r in lcd.read_stream(rt)?.chunks_exact(12) {
                retention_ms.insert(u32_at(r, 4)?, u32_at(r, 0)?);
            }
        }

        let mut precursors = HashMap::new();
        let dda = "/QTFL RawData/DDA";
        if lcd.has_stream(dda) {
            let b = lcd.read_stream(dda)?;
            for rec in pb_all(&pb_fields(&b)?, 10) {
                let Some(rec) = rec.as_message() else { continue };
                let Some(sel) = pb_msg(&rec, 60) else { continue };
                let (Some(scan), Some(ion)) = (pb_i64(&sel, 30), pb_msg(&sel, 70)) else { continue };
                if let Some(mz) = pb_i64(&ion, 10) {
                    precursors.insert(
                        scan as u32,
                        QtofPrecursor { mz: mz as f64 / 1e9, intensity: pb_i64(&ion, 20).unwrap_or(0) as f64 },
                    );
                }
            }
        }

        Ok(Self {
            events,
            calibrations,
            corrections,
            calibration_subset,
            centroid_index,
            profile_index,
            retention_ms,
            precursors,
        })
    }

    pub fn len(&self) -> usize {
        self.centroid_index.len()
    }

    pub fn is_empty(&self) -> bool {
        self.centroid_index.is_empty()
    }

    pub fn event(&self, index: usize) -> io::Result<&QtofEvent> {
        let rec = self.centroid_index.get(index).ok_or_else(|| invalid("scan index out of range"))?;
        self.events
            .get((rec.event as usize).wrapping_sub(1))
            .ok_or_else(|| invalid(format!("scan {} names unknown event {}", index + 1, rec.event)))
    }

    /// Retention time in milliseconds of the 0-based scan.
    pub fn retention_ms(&self, index: usize) -> Option<u32> {
        self.retention_ms.get(&(index as u32 + 1)).copied()
    }

    /// The precursor recorded for the 0-based scan.
    pub fn precursor(&self, index: usize) -> Option<QtofPrecursor> {
        self.precursors.get(&(index as u32 + 1)).copied()
    }

    pub fn has_profile(&self, index: usize) -> bool {
        match (self.profile_index.get(index), self.centroid_index.get(index)) {
            (Some(p), Some(c)) => p.event == c.event,
            _ => false,
        }
    }

    /// The function from a stored 64 bit time to m/z.
    fn mz_function(&self, event: &QtofEvent, header: &QtofHeader) -> io::Result<impl Fn(f64) -> f64> {
        let k = if event.positive { 0 } else { 1 };
        let subset = self.calibration_subset.unwrap_or(header.calibration_subset());
        let cal = *self.calibrations[k]
            .get(subset)
            .ok_or_else(|| invalid(format!("calibration subset {subset} is missing")))?;
        let corr = self.corrections[k];
        Ok(move |x: f64| {
            let x = match corr {
                Some(c) => x * c.scale + c.offset,
                None => x,
            };
            cal.mz(x / 1e12)
        })
    }

    /// The stored centroids of a 0-based scan, as m/z and detector counts.
    pub fn read_centroids(&self, lcd: &mut LcdFile, index: usize) -> io::Result<(Vec<f64>, Vec<f32>)> {
        let event = self.event(index)?.clone();
        let rec = self.centroid_index[index];
        let header = QtofHeader::parse(&lcd.read_range(QTOF_CENTROID_DATA, rec.offset, 64)?)?;
        let width = header.value_width() as usize;
        if !matches!(width, 1 | 2 | 4) {
            return Err(invalid(format!("scan {}: unsupported intensity width {width}", index + 1)));
        }
        let n = header.payload_len() / (8 + width);
        if n == 0 {
            return Ok((Vec::new(), Vec::new()));
        }
        let b = lcd.read_range(QTOF_CENTROID_DATA, rec.offset + 64, n * (8 + width))?;
        let f = self.mz_function(&event, &header)?;
        let mut mz = Vec::with_capacity(n);
        let mut intensity = Vec::with_capacity(n);
        for k in 0..n {
            mz.push(f(u64_at(&b, 8 * k)? as f64));
            let o = 8 * n + width * k;
            let v = match width {
                1 => b[o] as u32,
                2 => u16::from_le_bytes([b[o], b[o + 1]]) as u32,
                _ => u32_at(&b, o)?,
            };
            intensity.push((v as f64 / event.intensity_divisor).round_ties_even() as f32);
        }
        Ok((mz, intensity))
    }

    /// The profile of a 0-based scan, as the vendor library reports it: the
    /// recorded samples, a zero sample on each side of every run of
    /// recorded samples, and zero intensity points at the two ends of the
    /// scan window.
    pub fn read_profile(&self, lcd: &mut LcdFile, index: usize) -> io::Result<Option<(Vec<f64>, Vec<f32>)>> {
        if !self.has_profile(index) {
            return Ok(None);
        }
        let event = self.event(index)?.clone();
        let rec = self.profile_index[index];
        let header = QtofHeader::parse(&lcd.read_range(QTOF_PROFILE_DATA, rec.offset, 64)?)?;
        if header.value_width() != 3 {
            log::warn!("Shimadzu scan {}: unsupported profile encoding {:#x}", index + 1, header.0[9]);
            return Ok(None);
        }
        let payload = lcd.read_range(QTOF_PROFILE_DATA, rec.offset + 64, header.payload_len())?;
        let Some(samples) = decode_profile(&payload, &header) else {
            log::warn!("Shimadzu scan {}: profile data not understood; skipped", index + 1);
            return Ok(None);
        };
        let f = self.mz_function(&event, &header)?;
        let first = header.first_block() as i64 * 512;
        let mz_of = |bin: i64| f(((bin + first) as u64 as f64) * 4294967296.0);
        let mut mz = vec![event.scan_low];
        let mut intensity = vec![0.0f32];
        let mut k = 0;
        while k < samples.len() {
            let mut e = k;
            while e + 1 < samples.len() && samples[e + 1].0 == samples[e].0 + 1 {
                e += 1;
            }
            mz.push(mz_of(samples[k].0 - 1));
            intensity.push(0.0);
            for (bin, v) in &samples[k..=e] {
                mz.push(mz_of(*bin));
                intensity.push((*v as f64 / event.intensity_divisor).round_ties_even() as f32);
            }
            mz.push(mz_of(samples[e].0 + 1));
            intensity.push(0.0);
            k = e + 1;
        }
        mz.push(event.scan_high);
        intensity.push(0.0);
        Ok(Some((mz, intensity)))
    }
}

/// Decode the run length coded samples of a profile record payload.
///
/// After 16 bytes and a table of 32 bit words comes a stream of 24 bit
/// words. A word with bit 23 set skips `(w & 0xff) + 1` samples; the
/// first word after a skip, and the first word at each multiple of 1024
/// samples inside a run, is a header and holds no sample; any other word is
/// the value of the next sample. The table length is
/// $\lfloor (last - first) / 2 \rfloor + 1$ words in the files studied, except
/// in one older file; when that position does not start with a skip the
/// stream starts at the first 4-aligned skip word.
fn decode_profile(payload: &[u8], header: &QtofHeader) -> Option<Vec<(i64, u32)>> {
    let span = header.last_block().checked_sub(header.first_block())? as usize;
    let is_skip = |o: usize| payload.get(o + 2).is_some_and(|b| b & 0x80 != 0);
    let mut starts = Vec::new();
    let expected = 16 + 4 * (span / 2 + 1);
    if is_skip(expected) {
        starts.push(expected);
    }
    if let Some(o) = (16..payload.len()).step_by(4).find(|o| is_skip(*o)) {
        if !starts.contains(&o) {
            starts.push(o);
        }
    }
    let limit = span as i64 * 512;
    let mut fallback = None;
    for s in starts {
        let samples = decode_runs(&payload[s..]);
        if samples.iter().any(|(b, _)| *b < 0 || *b >= limit) {
            continue;
        }
        if samples.iter().map(|(_, v)| *v).max().unwrap_or(0) == header.base_peak() {
            return Some(samples);
        }
        fallback.get_or_insert(samples);
    }
    fallback
}

fn decode_runs(stream: &[u8]) -> Vec<(i64, u32)> {
    let mut pos: i64 = 0;
    let mut out = Vec::new();
    let mut expect_header = true;
    let mut header_at: i64 = -1;
    for w in stream.chunks_exact(3) {
        let w = w[0] as u32 | (w[1] as u32) << 8 | (w[2] as u32) << 16;
        if w & 0x80_0000 != 0 {
            // bits 8 to 22 are mostly zero; where set (seen in intense
            // MS/MS scans, always with a skip of 2) they look like a weak
            // sample value whose position is not known: it is dropped
            pos += (w & 0xff) as i64 + 1;
            expect_header = true;
            continue;
        }
        if expect_header {
            expect_header = false;
            header_at = pos;
            continue;
        }
        if pos % 1024 == 0 && header_at != pos {
            header_at = pos;
            continue;
        }
        out.push((pos, w));
        pos += 1;
    }
    out
}

// ---------------------------------------------------------------------------
// Triple quadrupole

/// One MRM transition of an event.
#[derive(Debug, Clone)]
pub struct TlmChannel {
    /// Precursor and product m/z, in units of 0.01.
    pub q1: u32,
    pub q3: u32,
    pub collision_energy: Option<f64>,
}

/// One acquisition event of a triple quadrupole run.
#[derive(Debug, Clone)]
pub struct TlmEvent {
    pub number: u32,
    pub segment: u32,
    pub channels: Vec<TlmChannel>,
    /// Retention times (milliseconds) and intensities per channel.
    pub times_ms: Vec<u32>,
    pub intensities: Vec<Vec<u32>>,
}

/// The `TLM Raw Data` storage of a triple quadrupole run.
#[derive(Debug, Clone)]
pub struct TlmData {
    pub events: Vec<TlmEvent>,
    /// Every MRM record in acquisition order: time and summed intensity.
    pub tic: Vec<(u32, u64)>,
    pub skipped_records: usize,
}

const TLM_MRM: u32 = 0xf;

impl TlmData {
    pub fn read(lcd: &mut LcdFile) -> io::Result<Self> {
        let index = lcd.read_stream("/TLM Raw Data/Spectrum Index")?;
        let raw = lcd.read_stream(TLM_RAW_DATA)?;
        let mut events: Vec<TlmEvent> = Vec::new();
        let mut by_number: HashMap<u32, usize> = HashMap::new();
        let mut tic = Vec::new();
        let mut skipped_records = 0;
        for r in index.chunks_exact(24) {
            let (len, offset) = (u32_at(r, 0)? as usize, u32_at(r, 8)? as usize);
            let rec = raw.get(offset..offset + len).ok_or_else(|| invalid("record outside MS Raw Data"))?;
            let ulen = u32_at(rec, 4)? as usize;
            let clen = u32_at(rec, 8)? as usize;
            let z = rec.get(12..12 + clen).ok_or_else(|| invalid("truncated compressed record"))?;
            let mut d = Vec::with_capacity(ulen);
            ZlibDecoder::new(z).read_to_end(&mut d)?;
            let time = u32_at(&d, 0)?;
            let number = u32_at(&d, 8)?;
            if u32_at(&d, 20)? & 0xffff != TLM_MRM {
                skipped_records += 1;
                continue;
            }
            let n = u32_at(&d, 40)? as usize;
            let mut chans = Vec::with_capacity(n);
            for k in 0..n {
                let o = 44 + 12 * k;
                chans.push((u32_at(&d, o)?, u32_at(&d, o + 4)?, u32_at(&d, o + 8)?));
            }
            tic.push((time, chans.iter().map(|c| c.2 as u64).sum()));
            let i = *by_number.entry(number).or_insert_with(|| {
                events.push(TlmEvent {
                    number,
                    segment: 1,
                    channels: chans
                        .iter()
                        .map(|c| TlmChannel { q1: c.0, q3: c.1, collision_energy: None })
                        .collect(),
                    times_ms: Vec::new(),
                    intensities: vec![Vec::new(); n],
                });
                events.len() - 1
            });
            let ev = &mut events[i];
            if ev.channels.len() != n {
                return Err(invalid(format!("event {number} changes its number of channels")));
            }
            ev.times_ms.push(time);
            for (k, c) in chans.iter().enumerate() {
                ev.intensities[k].push(c.2);
            }
        }
        events.sort_by_key(|e| e.number);

        // segment of each event
        let status = "/TLM Raw Data/Status";
        if lcd.has_stream(status) {
            let b = lcd.read_stream(status)?;
            for ev in events.iter_mut() {
                let o = 184 + 24 * (ev.number as usize - 1);
                if let Ok(s) = u32_at(&b, o) {
                    if s > 0 {
                        ev.segment = s;
                    }
                }
            }
        }

        // collision energies, from the method's event and channel records
        let params = "/TLM Raw Data/Mass Parameters";
        if lcd.has_stream(params) {
            let b = lcd.read_stream(params)?;
            let method = tlm_method_channels(&b);
            for ev in events.iter_mut() {
                let Some(chans) = method.get(ev.number as usize - 1) else { continue };
                if chans.len() != ev.channels.len() {
                    continue;
                }
                for (c, (q1, q3, ce)) in ev.channels.iter_mut().zip(chans) {
                    if *q1 == c.q1 as i64 * 100 && *q3 == c.q3 as i64 * 100 {
                        c.collision_energy = Some(*ce);
                    }
                }
            }
        }
        Ok(Self { events, tic, skipped_records })
    }
}

/// Channels (Q1 and Q3 in units of $10^{-4}$, collision energy) of each
/// event of the method stored in `TLM Raw Data/Mass Parameters`.
///
/// From byte 256 the stream is a sequence of records, each a 32 bit flag, a
/// 32 bit total size and a 16 bit version. An event starts with a 156 byte
/// record; each of its MRM channels is a 110 byte record.
fn tlm_method_channels(b: &[u8]) -> Vec<Vec<(i64, i64, f64)>> {
    let mut out: Vec<Vec<(i64, i64, f64)>> = Vec::new();
    let mut p = 256;
    while p + 10 <= b.len() {
        let (Ok(size), Ok(_)) = (u32_at(b, p + 4), u32_at(b, p)) else { break };
        let size = size as usize;
        if size < 10 || p + size > b.len() {
            break;
        }
        let payload = &b[p + 10..p + size];
        match size {
            156 => out.push(Vec::new()),
            110 => {
                if let (Some(ev), Ok(q1), Ok(q3), Ok(ce)) =
                    (out.last_mut(), i32_at(payload, 0), i32_at(payload, 4), i32_at(payload, 92))
                {
                    ev.push((q1 as i64, q3 as i64, -(ce as f64) / 1000.0));
                }
            }
            _ => {}
        }
        p += size;
    }
    out
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn test_pb_fields() {
        // field 10 varint 13, field 20 { field 10 varint 2 }, field 5 fixed64 1.5
        let mut b = vec![0x50, 0x0d, 0xa2, 0x01, 0x02, 0x50, 0x02, 0x29];
        b.extend_from_slice(&1.5f64.to_le_bytes());
        let f = pb_fields(&b).unwrap();
        assert_eq!(pb_i64(&f, 10), Some(13));
        assert_eq!(pb_msg(&f, 20).and_then(|m| pb_i64(&m, 10)), Some(2));
        assert_eq!(pb_first(&f, 5).and_then(|v| v.as_f64()), Some(1.5));
    }

    #[test]
    fn test_decode_runs() {
        // skip 10, header, two values, skip 1, header, a value
        let words: [u32; 7] = [0x80_0009, 4, 100, 200, 0x80_0000, 0, 7];
        let b: Vec<u8> = words.iter().flat_map(|w| w.to_le_bytes()[..3].to_vec()).collect();
        assert_eq!(decode_runs(&b), vec![(10, 100), (11, 200), (13, 7)]);
    }

    #[test]
    fn test_decode_runs_block_header() {
        // a run crossing sample 1024 carries a header word there
        let words: [u32; 8] = [0x80_00ff, 0x80_00ff, 0x80_00ff, 0x80_00fd, 0, 5, 9, 6];
        let b: Vec<u8> = words.iter().flat_map(|w| w.to_le_bytes()[..3].to_vec()).collect();
        assert_eq!(decode_runs(&b), vec![(1022, 5), (1023, 9)]);
        let words: [u32; 9] = [0x80_00ff, 0x80_00ff, 0x80_00ff, 0x80_00fd, 0, 5, 9, 2, 6];
        let b: Vec<u8> = words.iter().flat_map(|w| w.to_le_bytes()[..3].to_vec()).collect();
        assert_eq!(decode_runs(&b), vec![(1022, 5), (1023, 9), (1024, 6)]);
    }

    #[test]
    fn test_calibration_fit() {
        let truth = TofCalibration { a: 46.8, b: 2.0 };
        let pts: Vec<(f64, f64)> = [126.9f64, 276.8, 426.7, 876.4].iter().map(|m| (*m, truth.a * m.sqrt() + truth.b)).collect();
        let c = TofCalibration::fit(&pts).unwrap();
        assert!((c.a - truth.a).abs() < 1e-9 && (c.b - truth.b).abs() < 1e-9);
        assert!((c.mz(truth.a * 500f64.sqrt() + truth.b) - 500.0).abs() < 1e-9);
    }
}
