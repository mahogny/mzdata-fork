//! `MSScan.bin`: one fixed size record per scan, laid out as described by
//! the `MSScan.xsd` schema stored next to it.
//!
//! The schema's `ScanRecordType` lists the record's fields in storage
//! order, packed without alignment, with the sizes of their XML Schema
//! types. Nested complex types are stored inline. The one repeated element,
//! `SpectrumParamValues`, holds a spectrum block descriptor per payload; the
//! number of descriptors follows from the record stride, which is
//! $(size(MSScan.bin) - header) / n_{scans}$ with the header size at byte
//! `0x58` and the number of scans from `MSTS.xml`. Elements after it (only
//! `Padding` seen) are not read.
//!
//! In some Q-TOF files `ChromScaleFactor` is declared `xs:double` but stored
//! as a 4 byte float; when the declared layout does not divide the stride,
//! that reading is tried.
use std::collections::HashMap;
use std::io;
use std::path::Path;

use super::xml::{self, Element};

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Prim {
    I8,
    U8,
    I16,
    U16,
    I32,
    U32,
    I64,
    U64,
    F32,
    F64,
}

impl Prim {
    fn from_xsd(t: &str) -> Option<Self> {
        let t = t.rsplit(':').next().unwrap_or(t);
        Some(match t {
            "byte" => Self::I8,
            "unsignedByte" => Self::U8,
            "short" => Self::I16,
            "unsignedShort" => Self::U16,
            "int" => Self::I32,
            "unsignedInt" => Self::U32,
            "long" => Self::I64,
            "unsignedLong" => Self::U64,
            "float" => Self::F32,
            "double" => Self::F64,
            _ => return None,
        })
    }

    fn size(self) -> usize {
        match self {
            Self::I8 | Self::U8 => 1,
            Self::I16 | Self::U16 => 2,
            Self::I32 | Self::U32 | Self::F32 => 4,
            Self::I64 | Self::U64 | Self::F64 => 8,
        }
    }

    fn read(self, b: &[u8]) -> f64 {
        macro_rules! le {
            ($t:ty) => {
                <$t>::from_le_bytes(b[..std::mem::size_of::<$t>()].try_into().unwrap()) as f64
            };
        }
        match self {
            Self::I8 => b[0] as i8 as f64,
            Self::U8 => b[0] as f64,
            Self::I16 => le!(i16),
            Self::U16 => le!(u16),
            Self::I32 => le!(i32),
            Self::U32 => le!(u32),
            Self::I64 => le!(i64),
            Self::U64 => le!(u64),
            Self::F32 => le!(f32),
            Self::F64 => le!(f64),
        }
    }
}

/// A flattened, ordered field list: dotted names for nested types.
type Fields = Vec<(String, Prim)>;

fn flatten(types: &HashMap<String, &Element>, el: &Element, prefix: &str, out: &mut Fields) -> io::Result<()> {
    let name = el.attr("name").ok_or_else(|| invalid("MSScan.xsd: element without name"))?;
    let full = if prefix.is_empty() { name.to_string() } else { format!("{prefix}.{name}") };
    if let Some(t) = el.attr("type") {
        if let Some(p) = Prim::from_xsd(t) {
            out.push((full, p));
            return Ok(());
        }
        let local = t.rsplit(':').next().unwrap_or(t);
        let ct = types.get(local).ok_or_else(|| invalid(format!("MSScan.xsd: unknown type {t}")))?;
        return flatten_sequence(types, ct, &full, out);
    }
    let ct = el
        .child("complexType")
        .ok_or_else(|| invalid(format!("MSScan.xsd: element {name} has no type")))?;
    flatten_sequence(types, ct, &full, out)
}

fn flatten_sequence(types: &HashMap<String, &Element>, ct: &Element, prefix: &str, out: &mut Fields) -> io::Result<()> {
    let seq = ct.child("sequence").ok_or_else(|| invalid("MSScan.xsd: complex type without sequence"))?;
    for el in seq.children_named("element") {
        flatten(types, el, prefix, out)?;
    }
    Ok(())
}

fn index(fields: &Fields) -> (HashMap<String, (usize, Prim)>, usize) {
    let mut map = HashMap::new();
    let mut off = 0;
    for (n, p) in fields {
        map.insert(n.clone(), (off, *p));
        off += p.size();
    }
    (map, off)
}

/// The fields of a flat record type of a schema (no repeated elements):
/// name to (offset, type), and the record size.
pub(crate) struct FlatLayout {
    fields: HashMap<String, (usize, Prim)>,
    pub size: usize,
}

impl FlatLayout {
    pub fn new(xsd: &Path, record_type: &str) -> io::Result<Self> {
        let root = xml::parse_file(xsd)?;
        let mut types = HashMap::new();
        for ct in root.children_named("complexType") {
            if let Some(n) = ct.attr("name") {
                types.insert(n.to_string(), ct);
            }
        }
        let rec = types
            .get(record_type)
            .ok_or_else(|| invalid(format!("{}: no {record_type}", xsd.display())))?;
        let mut fields = Fields::new();
        flatten_sequence(&types, rec, "", &mut fields)?;
        let (fields, size) = index(&fields);
        Ok(Self { fields, size })
    }

    pub fn get(&self, rec: &[u8], name: &str) -> Option<f64> {
        let (off, p) = self.fields.get(name)?;
        Some(p.read(&rec[*off..]))
    }

    pub fn has(&self, name: &str) -> bool {
        self.fields.contains_key(name)
    }
}

/// The layout of the records of one `MSScan.bin`.
#[derive(Debug, Clone)]
pub(crate) struct ScanLayout {
    pub stride: usize,
    fields: HashMap<String, (usize, Prim)>,
    blocks_offset: usize,
    block_size: usize,
    block_fields: HashMap<String, (usize, Prim)>,
    pub n_blocks: usize,
}

impl ScanLayout {
    pub fn new(xsd: &Path, file_size: u64, header_size: u64, n_scans: usize) -> io::Result<Self> {
        let root = xml::parse_file(xsd)?;
        let mut types = HashMap::new();
        for ct in root.children_named("complexType") {
            if let Some(n) = ct.attr("name") {
                types.insert(n.to_string(), ct);
            }
        }
        let rec = types.get("ScanRecordType").ok_or_else(|| invalid("MSScan.xsd: no ScanRecordType"))?;
        let seq = rec.child("sequence").ok_or_else(|| invalid("MSScan.xsd: ScanRecordType without sequence"))?;
        let mut head = Fields::new();
        let mut block = None;
        for el in seq.children_named("element") {
            if el.attr("maxOccurs") == Some("unbounded") {
                let mut f = Fields::new();
                flatten(&types, el, "", &mut f)?;
                // strip the element's own name from the block field names
                let f = f
                    .into_iter()
                    .map(|(n, p)| (n.split_once('.').map(|(_, r)| r.to_string()).unwrap_or(n), p))
                    .collect::<Fields>();
                block = Some(f);
                break;
            }
            flatten(&types, el, "", &mut head)?;
        }
        let block = block.ok_or_else(|| invalid("MSScan.xsd: no repeated SpectrumParamValues element"))?;
        if n_scans == 0 {
            return Err(invalid("MSScan.bin: no scans"));
        }
        let payload = file_size.checked_sub(header_size).ok_or_else(|| invalid("MSScan.bin: shorter than its header"))?;
        if payload % n_scans as u64 != 0 {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!(
                    "MSScan.bin: {payload} record bytes do not divide into {n_scans} scans \
                     (preallocated scan files of early MassHunter versions are not supported)"
                ),
            ));
        }
        let stride = (payload / n_scans as u64) as usize;
        let (block_fields, block_size) = index(&block);
        if block_size == 0 {
            return Err(invalid("MSScan.xsd: empty SpectrumParamValues"));
        }
        let mut candidates = vec![head.clone()];
        if head.iter().any(|(n, p)| n == "ChromScaleFactor" && *p == Prim::F64) {
            candidates.push(
                head.iter()
                    .map(|(n, p)| (n.clone(), if n == "ChromScaleFactor" { Prim::F32 } else { *p }))
                    .collect(),
            );
        }
        for cand in candidates {
            let (fields, head_size) = index(&cand);
            if stride > head_size && (stride - head_size).is_multiple_of(block_size) {
                return Ok(Self {
                    stride,
                    fields,
                    blocks_offset: head_size,
                    block_size,
                    block_fields,
                    n_blocks: (stride - head_size) / block_size,
                });
            }
        }
        Err(invalid(format!("MSScan.bin: record stride {stride} does not match MSScan.xsd")))
    }

    pub fn get(&self, rec: &[u8], name: &str) -> Option<f64> {
        let (off, p) = self.fields.get(name)?;
        Some(p.read(&rec[*off..]))
    }

    pub fn block_get(&self, rec: &[u8], block: usize, name: &str) -> Option<f64> {
        let (off, p) = self.block_fields.get(name)?;
        Some(p.read(&rec[self.blocks_offset + block * self.block_size + off..]))
    }
}

/// A spectrum payload descriptor (`SpectrumParamsType`).
#[derive(Debug, Clone)]
pub struct SpectrumBlock {
    /// Position of the descriptor in the record
    pub slot: usize,
    pub format_id: i32,
    pub offset: u64,
    pub byte_count: u64,
    pub point_count: usize,
    pub min_x: Option<f64>,
    pub max_x: Option<f64>,
}

/// The fields of a scan record that the reader uses.
#[derive(Debug, Clone)]
pub struct ScanRecord {
    pub scan_id: i64,
    pub scan_method_id: Option<i64>,
    pub time_segment_id: Option<i64>,
    /// Minutes
    pub scan_time: f64,
    pub ms_level: u8,
    pub scan_type: i64,
    pub tic: f64,
    pub base_peak_mz: f64,
    pub base_peak_value: f64,
    pub ion_polarity: Option<i64>,
    pub fragmentor: Option<f64>,
    pub collision_energy: Option<f64>,
    pub mz_of_interest: Option<f64>,
    pub measured_mass_range: Option<(f64, f64)>,
    pub calibration_id: Option<i64>,
    pub blocks: Vec<SpectrumBlock>,
    /// Ion mobility drift time (ms), for the drift bin scans of IM-QTOF
    /// data.
    pub drift_time: Option<f64>,
}

impl ScanLayout {
    pub fn record(&self, rec: &[u8]) -> io::Result<ScanRecord> {
        let req = |name: &str| self.get(rec, name).ok_or_else(|| invalid(format!("MSScan.xsd: no field {name}")));
        let mut blocks = Vec::with_capacity(self.n_blocks);
        for slot in 0..self.n_blocks {
            let g = |name: &str| self.block_get(rec, slot, name);
            let breq = |name: &str| g(name).ok_or_else(|| invalid(format!("MSScan.xsd: no block field {name}")));
            blocks.push(SpectrumBlock {
                slot,
                format_id: breq("SpectrumFormatID")? as i32,
                offset: breq("SpectrumOffset")? as u64,
                byte_count: breq("ByteCount")? as u64,
                point_count: breq("PointCount")? as usize,
                min_x: g("MinX"),
                max_x: g("MaxX"),
            });
        }
        let range = match (self.get(rec, "MeasuredMassRangeMin"), self.get(rec, "MeasuredMassRangeMax")) {
            (Some(a), Some(b)) => Some((a, b)),
            _ => None,
        };
        Ok(ScanRecord {
            scan_id: req("ScanID")? as i64,
            scan_method_id: self.get(rec, "ScanMethodID").map(|v| v as i64),
            time_segment_id: self.get(rec, "TimeSegmentID").map(|v| v as i64),
            scan_time: req("ScanTime")?,
            ms_level: req("MSLevel")? as u8,
            scan_type: req("ScanType")? as i64,
            tic: self.get(rec, "TIC").unwrap_or(0.0),
            base_peak_mz: self.get(rec, "BasePeakMZ").unwrap_or(0.0),
            base_peak_value: self.get(rec, "BasePeakValue").unwrap_or(0.0),
            ion_polarity: self.get(rec, "IonPolarity").map(|v| v as i64),
            fragmentor: self.get(rec, "Fragmentor"),
            collision_energy: self.get(rec, "CollisionEnergy"),
            mz_of_interest: self.get(rec, "MzOfInterest"),
            measured_mass_range: range,
            calibration_id: self.get(rec, "CalibrationID").map(|v| v as i64),
            blocks,
            drift_time: None,
        })
    }
}
