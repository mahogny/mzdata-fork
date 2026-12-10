//! Per-device metadata: run header, instrument id, status and error logs,
//! and for mass spectrometer devices the scan event tables, trailer extra
//! descriptors, tune data, scan index and per-scan trailer events.

use std::io;

use super::bytes::{rd_f32, rd_f64, rd_i16, rd_i32, rd_u16, rd_u32, ByteSource, Cursor};
use super::file::{DeviceType, VirtualController};
use super::structs::*;

fn read_prev<T>(c: &mut Cursor, size: usize, prev_size: usize, parse: impl FnOnce(&[u8]) -> T) -> io::Result<T> {
    let src = c.bytes(prev_size)?;
    let mut buf = vec![0u8; size];
    buf[..prev_size].copy_from_slice(&src);
    Ok(parse(&buf))
}

#[derive(Debug, Clone)]
pub struct RunHeader {
    pub s: RunHeaderStruct,
}

impl RunHeader {
    fn load(c: &mut Cursor, rev: u16) -> io::Result<Self> {
        let sz = RunHeaderStruct::SIZE;
        let p = RunHeaderStruct::parse;
        let mut s = if rev >= 66 {
            c.read_struct(sz, p)?
        } else if rev >= 64 {
            read_prev(c, sz, RunHeaderStruct5::SIZE, p)?
        } else if rev >= 49 {
            read_prev(c, sz, RunHeaderStruct4::SIZE, p)?
        } else if rev >= 40 {
            read_prev(c, sz, RunHeaderStruct3::SIZE, p)?
        } else {
            read_prev(c, sz, RunHeaderStruct2::SIZE, p)?
        };
        if rev < 40 {
            s.tolerance_unit = 2;
        }
        if rev < 49 {
            s.filter_mass_precision = 2;
        }
        if rev <= 63 {
            s.spect_pos = s.spect_pos32_bit as u32 as i64;
            s.packet_pos = s.packet_pos32_bit as u32 as i64;
            s.status_log_pos = s.status_log_pos32_bit as u32 as i64;
            s.error_log_pos = s.error_log_pos32_bit as u32 as i64;
            s.run_header_pos = s.run_header_pos32_bit as u32 as i64;
            s.trailer_scan_events_pos = s.trailer_scan_events_pos32_bit as u32 as i64;
            s.trailer_extra_pos = s.trailer_extra_pos32_bit as u32 as i64;
            let old = &s.controller_info_ver4;
            s.controller_info = VirtualControllerInfoStruct {
                virtual_device_type: old.virtual_device_type,
                virtual_device_index: old.virtual_device_index,
                offset: old.offset as i64,
            };
        }
        Ok(Self { s })
    }

    pub fn num_spectra(&self) -> usize {
        if self.s.last_spectrum > 0 {
            (self.s.last_spectrum - self.s.first_spectrum + 1).max(0) as usize
        } else {
            0
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct InstrumentId {
    pub info: InstIdInfoStruct,
    pub channel_labels: Vec<String>,
    pub name: String,
    pub model: String,
    pub serial_number: String,
    pub software_version: String,
    pub hardware_version: String,
    pub flags: String,
    pub axis_label_x: String,
    pub axis_label_y: String,
}

impl InstrumentId {
    fn load(c: &mut Cursor, rev: u16) -> io::Result<Self> {
        let info = if rev >= 45 {
            c.read_struct(InstIdInfoStruct::SIZE, InstIdInfoStruct::parse)?
        } else {
            let mut i = read_prev(c, InstIdInfoStruct::SIZE, OldInstidinfo1::SIZE, InstIdInfoStruct::parse)?;
            i.absorbance_unit = 0;
            i
        };
        let mut r = InstrumentId {
            info,
            channel_labels: c.strings()?,
            name: c.string()?,
            model: c.string()?,
            serial_number: c.string()?,
            software_version: c.string()?,
            hardware_version: c.string()?,
            ..Default::default()
        };
        if rev >= 32 {
            r.flags = c.string()?;
        }
        if rev >= 37 {
            r.axis_label_x = c.string()?;
            r.axis_label_y = c.string()?;
        }
        Ok(r)
    }
}

/// Value kinds of generic label/value records (status log, trailer extra,
/// tune data).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DataType {
    Empty,
    Char,
    TrueFalse,
    YesNo,
    OnOff,
    UnsignedChar,
    Short,
    UnsignedShort,
    Long,
    UnsignedLong,
    Float,
    Double,
    CharString,
    WideCharString,
    Unknown(i32),
}

impl From<i32> for DataType {
    fn from(v: i32) -> Self {
        use DataType::*;
        match v {
            0 => Empty,
            1 => Char,
            2 => TrueFalse,
            3 => YesNo,
            4 => OnOff,
            5 => UnsignedChar,
            6 => Short,
            7 => UnsignedShort,
            8 => Long,
            9 => UnsignedLong,
            10 => Float,
            11 => Double,
            12 => CharString,
            13 => WideCharString,
            x => Unknown(x),
        }
    }
}

impl DataType {
    fn unit_size(self) -> u32 {
        use DataType::*;
        match self {
            Empty | Unknown(_) => 0,
            Char | TrueFalse | YesNo | OnOff | UnsignedChar | CharString => 1,
            Short | UnsignedShort | WideCharString => 2,
            Long | UnsignedLong | Float => 4,
            Double => 8,
        }
    }
}

#[derive(Debug, Clone)]
pub struct DataDescriptor {
    pub data_type: DataType,
    /// For floats: display precision (low 16 bits). For strings: length in
    /// characters.
    pub length_or_precision: u32,
    pub scientific: bool,
    pub label: String,
    pub size: u32,
    pub offset: u32,
}

/// A decoded generic value.
#[derive(Debug, Clone, PartialEq)]
pub enum GenericValue {
    Empty,
    Bool(bool),
    Int(i64),
    Float(f64),
    Text(String),
}

impl std::fmt::Display for GenericValue {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            GenericValue::Empty => Ok(()),
            GenericValue::Bool(b) => write!(f, "{b}"),
            GenericValue::Int(i) => write!(f, "{i}"),
            GenericValue::Float(x) => write!(f, "{x}"),
            GenericValue::Text(s) => write!(f, "{s}"),
        }
    }
}

impl GenericValue {
    pub fn as_f64(&self) -> Option<f64> {
        match self {
            GenericValue::Int(i) => Some(*i as f64),
            GenericValue::Float(x) => Some(*x),
            GenericValue::Text(s) => s.trim().parse().ok(),
            GenericValue::Bool(b) => Some(*b as u8 as f64),
            GenericValue::Empty => None,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct DataDescriptors {
    pub items: Vec<DataDescriptor>,
    pub total_size: u32,
}

impl DataDescriptors {
    fn load(c: &mut Cursor) -> io::Result<Self> {
        let n = c.i32()?;
        let mut items = Vec::with_capacity(n.max(0) as usize);
        let mut total = 0u32;
        for _ in 0..n.max(0) {
            let data_type = DataType::from(c.i32()?);
            let raw = c.u32()?;
            let label = c.string()?;
            let (lp, count) = match data_type {
                DataType::Float | DataType::Double => (raw & 0xFFFF, 1),
                DataType::CharString | DataType::WideCharString => (raw, raw),
                _ => (raw, 1),
            };
            let scientific = matches!(data_type, DataType::Float | DataType::Double) && (raw >> 16) != 0;
            let size = data_type.unit_size() * count;
            items.push(DataDescriptor {
                data_type,
                length_or_precision: lp,
                scientific,
                label,
                size,
                offset: total,
            });
            total += size;
        }
        Ok(Self { items, total_size: total })
    }

    /// Decode one record.
    pub fn decode(&self, rec: &[u8]) -> Vec<GenericValue> {
        self.items.iter().map(|d| decode_value(d, &rec[d.offset as usize..(d.offset + d.size) as usize])).collect()
    }

    pub fn index_of(&self, label: &str) -> Option<usize> {
        self.items.iter().position(|d| d.label.trim_end_matches(':').trim() == label)
    }
}

impl DataDescriptor {
    /// Render a value of this descriptor as display text, using the
    /// descriptor's precision for floating point values.
    pub fn format_value(&self, v: &GenericValue) -> String {
        match (v, self.data_type) {
            (GenericValue::Float(x), _) => {
                let p = (self.length_or_precision & 0xFFFF) as usize;
                if self.scientific {
                    format!("{x:.p$e}")
                } else {
                    format!("{x:.p$}")
                }
            }
            (GenericValue::Bool(b), DataType::YesNo) => (if *b { "Yes" } else { "No" }).into(),
            (GenericValue::Bool(b), DataType::OnOff) => (if *b { "On" } else { "Off" }).into(),
            (GenericValue::Bool(b), _) => (if *b { "True" } else { "False" }).into(),
            (v, _) => v.to_string(),
        }
    }
}

fn decode_value(d: &DataDescriptor, b: &[u8]) -> GenericValue {
    use DataType::*;
    match d.data_type {
        Empty | Unknown(_) => GenericValue::Empty,
        Char => GenericValue::Int(b[0] as i8 as i64),
        UnsignedChar => GenericValue::Int(b[0] as i64),
        TrueFalse | YesNo | OnOff => GenericValue::Bool(b[0] != 0),
        Short => GenericValue::Int(rd_i16(b, 0) as i64),
        UnsignedShort => GenericValue::Int(rd_u16(b, 0) as i64),
        Long => GenericValue::Int(rd_i32(b, 0) as i64),
        UnsignedLong => GenericValue::Int(rd_u32(b, 0) as i64),
        Float => GenericValue::Float(rd_f32(b, 0) as f64),
        Double => GenericValue::Float(rd_f64(b, 0)),
        CharString => GenericValue::Text(b.iter().take_while(|c| **c != 0).map(|c| *c as char).collect()),
        WideCharString => {
            let units: Vec<u16> = (0..b.len() / 2).map(|i| rd_u16(b, 2 * i)).take_while(|c| *c != 0).collect();
            GenericValue::Text(String::from_utf16_lossy(&units))
        }
    }
}

/// Fixed-size records described by a `DataDescriptors` table, stored
/// contiguously at an absolute file offset.
#[derive(Debug, Clone, Default)]
pub struct GenericRecords {
    pub descriptors: DataDescriptors,
    pub offset: u64,
    pub count: usize,
    /// Bytes before each record (4 for the status log's retention time).
    pub prefix: u32,
}

impl GenericRecords {
    pub fn stride(&self) -> u64 {
        (self.descriptors.total_size + self.prefix) as u64
    }

    pub fn total_size(&self) -> u64 {
        self.stride() * self.count as u64
    }

    pub fn record_bytes(&self, src: &dyn ByteSource, i: usize) -> io::Result<Vec<u8>> {
        let mut buf = vec![0u8; self.stride() as usize];
        src.read_at(self.offset + self.stride() * i as u64, &mut buf)?;
        Ok(buf)
    }

    pub fn record(&self, src: &dyn ByteSource, i: usize) -> io::Result<Vec<GenericValue>> {
        let b = self.record_bytes(src, i)?;
        Ok(self.descriptors.decode(&b[self.prefix as usize..]))
    }

    /// Retention time prefix of a status log record.
    pub fn record_time(&self, src: &dyn ByteSource, i: usize) -> io::Result<f32> {
        let mut b = [0u8; 4];
        src.read_at(self.offset + self.stride() * i as u64, &mut b)?;
        Ok(f32::from_le_bytes(b))
    }
}

#[derive(Debug, Clone)]
pub struct ErrorLogItem {
    pub time: f32,
    pub message: String,
}

#[derive(Debug, Clone, Default)]
pub struct Reaction {
    pub precursor_mass: f64,
    pub isolation_width: f64,
    pub collision_energy: f64,
    /// Raw validity word; low bit is the energy-valid flag, upper bits carry
    /// the activation type and multiple-activation flag.
    pub collision_energy_valid_ex: u32,
    pub precursor_range_is_valid: bool,
    pub first_precursor_mass: f64,
    pub last_precursor_mass: f64,
    pub isolation_width_offset: f64,
}

impl Reaction {
    /// The validity word with the energy-valid bit normalized: when the
    /// energy-valid bit is set it is cleared, otherwise it is set.
    fn activation_word(&self) -> u32 {
        let v = self.collision_energy_valid_ex;
        if v & 1 != 0 {
            v & 0xFFFE
        } else {
            v | 1
        }
    }

    /// Activation type code (0 = CID, 1 = MPD, 2 = ECD, 3 = PQD, 4 = ETD,
    /// 5 = HCD, 6 = any, 7 = SA, 8 = PTR, 9 = NETD, 10 = NPTR, 11 = UVPD,
    /// 12 = EID, ...).
    pub fn activation_type(&self) -> u32 {
        let w = self.activation_word();
        if w == 0 {
            return 0;
        }
        let t = (w >> 1) & 0xFF;
        if t < 38 {
            t
        } else {
            0
        }
    }

    /// Whether this reaction is combined with the next one in a multiple
    /// activation (e.g. ETD followed by supplemental HCD).
    pub fn multiple_activation(&self) -> bool {
        let w = self.activation_word();
        w != 0 && (w & 0x1000) != 0
    }

    fn load(c: &mut Cursor, rev: u16) -> io::Result<Self> {
        let full = MsReactionStruct::SIZE;
        let n = if rev >= 66 {
            full
        } else if rev >= 65 {
            MsReactionStruct3::SIZE
        } else if rev < 31 {
            MsReactionStruct1::SIZE
        } else {
            MsReactionStruct2::SIZE
        };
        let src = c.bytes(n)?;
        let mut a = vec![0u8; full];
        a[..n].copy_from_slice(&src);
        let mut r = Reaction {
            precursor_mass: rd_f64(&a, 0),
            isolation_width: rd_f64(&a, 8),
            collision_energy: rd_f64(&a, 16),
            collision_energy_valid_ex: if rev < 31 { 1 } else { rd_u32(&a, 24) },
            precursor_range_is_valid: rd_i32(&a, 28) > 0,
            first_precursor_mass: rd_f64(&a, 32),
            last_precursor_mass: rd_f64(&a, 40),
            isolation_width_offset: if rev < 66 { 0.0 } else { rd_f64(&a, 48) },
        };
        if rev < 65 {
            r.precursor_range_is_valid = false;
            r.first_precursor_mass = 0.0;
            r.last_precursor_mass = 0.0;
        }
        Ok(r)
    }
}

#[derive(Debug, Clone, Default)]
pub struct ScanEvent {
    pub info: ScanEventInfoStruct,
    pub reactions: Vec<Reaction>,
    pub mass_ranges: Vec<(f64, f64)>,
    pub mass_calibrators: Vec<f64>,
    pub source_fragmentations: Vec<f64>,
    pub source_fragmentation_mass_ranges: Vec<(f64, f64)>,
    pub name: String,
}

impl ScanEvent {
    fn read_info(c: &mut Cursor, rev: u16) -> io::Result<ScanEventInfoStruct> {
        let sz = ScanEventInfoStruct::SIZE;
        let p = ScanEventInfoStruct::parse;
        let mut s = if rev >= 65 {
            c.read_struct(sz, p)?
        } else if rev >= 63 {
            read_prev(c, sz, ScanEventInfoStruct63::SIZE, p)?
        } else if rev >= 62 {
            read_prev(c, sz, ScanEventInfoStruct62::SIZE, p)?
        } else if rev >= 54 {
            read_prev(c, sz, ScanEventInfoStruct54::SIZE, p)?
        } else if rev >= 51 {
            read_prev(c, sz, ScanEventInfoStruct51::SIZE, p)?
        } else if rev >= 48 {
            read_prev(c, sz, ScanEventInfoStruct50::SIZE, p)?
        } else if rev >= 31 {
            read_prev(c, sz, ScanEventInfoStruct3::SIZE, p)?
        } else if rev < 30 {
            let a = c.bytes(ScanEventInfoStruct2::SIZE)?;
            ScanEventInfoStruct {
                is_valid: a[0] & 1,
                is_custom: a[0] & 2,
                corona: 2,
                detector: 1,
                polarity: a[1],
                scan_data_type: a[2],
                ms_order: a[3] as i8,
                scan_type: a[4],
                source_fragmentation: a[5],
                turbo_scan: a[6],
                dependent_data: a[7],
                ionization_mode: a[8],
                detector_value: rd_f64(&a, 16),
                ..Default::default()
            }
        } else {
            read_prev(c, sz, ScanEventInfoStruct2::SIZE, p)?
        };
        // Defaults for fields that did not exist in older revisions.
        if rev < 65 {
            if rev < 63 {
                if rev < 62 {
                    if rev < 54 {
                        if rev < 51 {
                            if rev < 48 {
                                if rev < 31 {
                                    s.scan_type_index = -1;
                                    s.source_fragmentation_type = 1;
                                }
                                s.wideband = 2;
                            }
                            // event encoding: internal 0, external 1, off 2, any 3
                            s.accurate_mass_type = 2;
                        }
                        s.mass_analyzer_type = 6;
                        s.sector_scan = 2;
                        s.lock = 2;
                        s.free_region = 2;
                        s.ultra = 2;
                        s.enhanced = 2;
                        s.multi_photon_dissociation_type = 1;
                        s.electron_capture_dissociation_type = 1;
                        s.photo_ionization = 2;
                    }
                    s.pulsed_q_dissociation_type = 2;
                    s.electron_transfer_dissociation_type = 2;
                    s.higher_energy_cid_type = 2;
                }
                s.supplemental_activation = 2;
                s.infrared_type = 2;
                s.multi_state_activation = 2;
                s.compensation_voltage = 2;
                s.compensation_voltage_type = 4;
            }
            s.multiplex = 2;
            s.param_a = 2;
            s.param_b = 2;
            s.param_f = 2;
            s.sps_multi_notch = 2;
            s.param_r = 2;
            s.param_v = 2;
        }
        Ok(s)
    }

    fn ranges(c: &mut Cursor) -> io::Result<Vec<(f64, f64)>> {
        let n = c.i32()?;
        (0..n.max(0)).map(|_| Ok((c.f64()?, c.f64()?))).collect()
    }

    fn doubles(c: &mut Cursor) -> io::Result<Vec<f64>> {
        let n = c.i32()?;
        (0..n.max(0)).map(|_| c.f64()).collect()
    }

    pub fn load(c: &mut Cursor, rev: u16) -> io::Result<Self> {
        let info = Self::read_info(c, rev)?;
        let nr = c.i32()?;
        let mut reactions = Vec::with_capacity(nr.max(0) as usize);
        for _ in 0..nr.max(0) {
            reactions.push(Reaction::load(c, rev)?);
        }
        let mass_ranges = Self::ranges(c)?;
        let mass_calibrators = Self::doubles(c)?;
        let source_fragmentations = Self::doubles(c)?;
        let source_fragmentation_mass_ranges = Self::ranges(c)?;
        let name = if rev >= 65 { c.string()? } else { String::new() };
        Ok(Self {
            info,
            reactions,
            mass_ranges,
            mass_calibrators,
            source_fragmentations,
            source_fragmentation_mass_ranges,
            name,
        })
    }
}

/// One entry of the scan index.
#[derive(Debug, Clone, Default)]
pub struct ScanIndexEntry {
    pub data_size: u32,
    pub trailer_offset: i32,
    pub scan_type_index: i32,
    pub scan_number: i32,
    pub packet_type: u32,
    pub number_packets: i32,
    pub start_time: f64,
    pub tic: f64,
    pub base_peak_intensity: f64,
    pub base_peak_mass: f64,
    pub low_mass: f64,
    pub high_mass: f64,
    pub data_offset: i64,
    pub cycle_number: i32,
}

impl ScanIndexEntry {
    pub fn record_size(rev: u16) -> usize {
        if rev >= 65 {
            ScanIndexStruct::SIZE
        } else if rev >= 64 {
            ScanIndexStruct2::SIZE
        } else {
            ScanIndexStruct1::SIZE
        }
    }

    pub fn parse(b: &[u8], rev: u16) -> Self {
        let mut e = ScanIndexEntry {
            trailer_offset: rd_i32(b, 4),
            scan_type_index: rd_i32(b, 8),
            scan_number: rd_i32(b, 12),
            packet_type: rd_u32(b, 16),
            number_packets: rd_i32(b, 20),
            start_time: rd_f64(b, 24),
            tic: rd_f64(b, 32),
            base_peak_intensity: rd_f64(b, 40),
            base_peak_mass: rd_f64(b, 48),
            low_mass: rd_f64(b, 56),
            high_mass: rd_f64(b, 64),
            ..Default::default()
        };
        if rev >= 65 {
            e.data_size = rd_u32(b, 0);
            e.data_offset = super::bytes::rd_i64(b, 72);
            e.cycle_number = rd_i32(b, 80);
        } else if rev >= 64 {
            e.data_offset = super::bytes::rd_i64(b, 72);
        } else {
            e.data_offset = rd_u32(b, 0) as i64;
        }
        e
    }

    /// Spectrum packet layout code (low 16 bits of the packet type word).
    pub fn packet_layout(&self) -> u32 {
        self.packet_type & 0xFFFF
    }

    pub fn high_packet_type_word(&self) -> u32 {
        self.packet_type >> 16
    }

    /// Scan event segment number (high 16 bits), or 0 if not specified.
    pub fn segment(&self) -> usize {
        if self.scan_type_index == -1 {
            0
        } else {
            (self.scan_type_index >> 16) as usize
        }
    }

    /// Scan event number within the segment (low 16 bits), or 0.
    pub fn event(&self) -> usize {
        if self.scan_type_index == -1 {
            0
        } else {
            (self.scan_type_index & 0xFFFF) as usize
        }
    }
}

/// Mass spectrometer specific part of a device.
#[derive(Debug, Clone, Default)]
pub struct MsDevice {
    /// Scan event templates, by segment.
    pub segments: Vec<Vec<ScanEvent>>,
    pub trailer_extra: GenericRecords,
    pub tune_data: GenericRecords,
    pub scan_index: Vec<ScanIndexEntry>,
    /// Per-scan trailer scan events (one per spectrum when present).
    pub trailer_scan_events: Vec<ScanEvent>,
}

#[derive(Debug, Clone)]
pub struct Device {
    pub controller: VirtualController,
    pub run_header: RunHeader,
    pub instrument: InstrumentId,
    pub status_log: GenericRecords,
    pub error_log: Vec<ErrorLogItem>,
    pub ms: Option<MsDevice>,
}

fn ctx<T>(r: io::Result<T>, what: &str, pos: u64) -> io::Result<T> {
    r.map_err(|e| io::Error::new(e.kind(), format!("{what} at offset {pos}: {e}")))
}

impl Device {
    pub fn load(src: &dyn ByteSource, controller: &VirtualController, rev: u16) -> io::Result<Self> {
        let base = controller.offset as u64;
        let mut c = Cursor::new(src, base);
        let run_header = ctx(RunHeader::load(&mut c, rev), "run header", base)?;
        let p = c.pos;
        let instrument = ctx(InstrumentId::load(&mut c, rev), "instrument id", p)?;

        // Status log: descriptors, then records of (f32 time + record).
        let p = c.pos;
        let status_desc = ctx(DataDescriptors::load(&mut c), "status log header", p)?;
        let mut status_log = GenericRecords {
            offset: c.pos,
            prefix: 4,
            ..Default::default()
        };
        if !status_desc.items.is_empty() {
            status_log.count = run_header.s.num_status_log.max(0) as usize;
        }
        status_log.descriptors = status_desc;
        c.pos += status_log.total_size();

        // Error log.
        let p = c.pos;
        let mut error_log = Vec::new();
        ctx(
            (|| {
                let _ = c.i32()?;
                for _ in 0..run_header.s.num_error_log.max(0) {
                    let time = c.f32()?;
                    let message = c.string()?;
                    error_log.push(ErrorLogItem { time, message });
                }
                Ok(())
            })(),
            "error log",
            p,
        )?;

        let ms = if controller.device_type == DeviceType::Ms {
            Some(Self::load_ms(&mut c, &run_header, rev)?)
        } else {
            None
        };
        Ok(Self {
            controller: controller.clone(),
            run_header,
            instrument,
            status_log,
            error_log,
            ms,
        })
    }

    fn load_ms(c: &mut Cursor, rh: &RunHeader, rev: u16) -> io::Result<MsDevice> {
        let nseg = c.i32()?;
        let mut segments = Vec::with_capacity(nseg.max(0) as usize);
        for _ in 0..nseg.max(0) {
            let nev = c.i32()?;
            let mut evs = Vec::with_capacity(nev.max(0) as usize);
            for _ in 0..nev.max(0) {
                let p = c.pos;
                evs.push(ctx(ScanEvent::load(c, rev), "scan event", p)?);
            }
            segments.push(evs);
        }

        let p = c.pos;
        let te_desc = ctx(DataDescriptors::load(c), "trailer extra header", p)?;
        let trailer_extra = GenericRecords {
            descriptors: te_desc,
            offset: rh.s.trailer_extra_pos as u64,
            count: rh.s.num_trailer_extra.max(0) as usize,
            prefix: 0,
        };

        let p = c.pos;
        let tune_desc = ctx(DataDescriptors::load(c), "tune data header", p)?;
        let tune_data = GenericRecords {
            descriptors: tune_desc,
            offset: c.pos,
            count: rh.s.num_tune_data.max(0) as usize,
            prefix: 0,
        };
        c.pos += tune_data.total_size();

        let n = rh.num_spectra();
        let rsz = ScanIndexEntry::record_size(rev);
        let p = c.pos;
        let raw = ctx(c.bytes(n * rsz), "scan index", p)?;
        let scan_index = (0..n).map(|i| ScanIndexEntry::parse(&raw[i * rsz..(i + 1) * rsz], rev)).collect();

        let mut trailer_scan_events = Vec::new();
        let nts = rh.s.num_trailer_scan_events.max(0) as usize;
        if nts > 0 {
            let _ = c.i32()?;
            trailer_scan_events.reserve(nts);
            for i in 0..nts {
                let p = c.pos;
                trailer_scan_events.push(ctx(ScanEvent::load(c, rev), &format!("trailer scan event {i}"), p)?);
            }
        }
        Ok(MsDevice {
            segments,
            trailer_extra,
            tune_data,
            scan_index,
            trailer_scan_events,
        })
    }
}
