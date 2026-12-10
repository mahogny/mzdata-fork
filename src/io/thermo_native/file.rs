//! File-level preamble: file header, sequence row, autosampler config and the
//! raw file info block that lists the virtual devices (controllers).

use std::io;

use super::bytes::{ByteSource, Cursor};
use super::structs::*;

/// Device kinds, as stored in the virtual controller table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DeviceType {
    None,
    Ms,
    MsAnalog,
    Analog,
    Pda,
    Uv,
    Status,
    Unknown(i32),
}

impl From<i32> for DeviceType {
    fn from(v: i32) -> Self {
        match v {
            -1 => Self::None,
            0 => Self::Ms,
            1 => Self::MsAnalog,
            2 => Self::Analog,
            3 => Self::Pda,
            4 => Self::Uv,
            5 => Self::Status,
            x => Self::Unknown(x),
        }
    }
}

#[derive(Debug, Clone)]
pub struct VirtualController {
    pub device_type: DeviceType,
    pub device_index: i32,
    pub offset: i64,
}

#[derive(Debug, Clone, Default)]
pub struct SequenceRow {
    pub info: SeqRowInfoStruct,
    pub cal_level: String,
    pub sample_name: String,
    pub sample_id: String,
    pub comment: String,
    pub user_texts: Vec<String>,
    pub inst: String,
    pub method: String,
    pub raw_file_name: String,
    pub path: String,
    pub vial: String,
    pub calib_file: String,
    pub barcode: String,
    pub barcode_status: i32,
    pub extra_user_columns: Vec<String>,
}

impl SequenceRow {
    fn load(c: &mut Cursor, rev: u16) -> io::Result<Self> {
        let info = c.read_struct(SeqRowInfoStruct::SIZE, SeqRowInfoStruct::parse)?;
        let mut r = SequenceRow {
            cal_level: c.string()?,
            sample_name: c.string()?,
            sample_id: c.string()?,
            comment: c.string()?,
            ..Default::default()
        };
        for _ in 0..5 {
            r.user_texts.push(c.string()?);
        }
        r.inst = c.string()?;
        r.method = c.string()?;
        r.raw_file_name = c.string()?;
        r.path = c.string()?;
        if rev >= 25 {
            r.vial = c.string()?;
            r.calib_file = c.string()?;
        } else {
            r.vial = info.vial_name.clone();
        }
        if rev >= 41 {
            r.barcode = c.string()?;
            r.barcode_status = c.i32()?;
        }
        if rev >= 58 {
            for _ in 0..15 {
                r.extra_user_columns.push(c.string()?);
            }
        }
        r.info = info;
        Ok(r)
    }
}

#[derive(Debug, Clone, Default)]
pub struct AutoSamplerConfig {
    pub info: AutoSamplerConfigStruct,
    pub tray_name: String,
}

impl AutoSamplerConfig {
    fn load(c: &mut Cursor, rev: u16) -> io::Result<Self> {
        if rev >= 36 {
            Ok(Self {
                info: c.read_struct(AutoSamplerConfigStruct::SIZE, AutoSamplerConfigStruct::parse)?,
                tray_name: c.string()?,
            })
        } else {
            Ok(Self {
                info: AutoSamplerConfigStruct {
                    tray_index: -1,
                    vial_index: -1,
                    vials_per_tray: -1,
                    vials_per_tray_x: -1,
                    vials_per_tray_y: -1,
                    tray_shape: 4,
                    ..Default::default()
                },
                tray_name: String::new(),
            })
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct RawFileInfo {
    pub info: RawFileInfoStruct,
    pub controllers: Vec<VirtualController>,
    pub user_labels: Vec<String>,
    pub computer_name: String,
}

/// Read a struct written by an older revision: `prev_size` bytes are read
/// into a zeroed buffer of the current struct's size, then parsed.
fn read_prev<T>(c: &mut Cursor, size: usize, prev_size: usize, parse: impl FnOnce(&[u8]) -> T) -> io::Result<T> {
    let src = c.bytes(prev_size)?;
    let mut buf = vec![0u8; size];
    buf[..prev_size].copy_from_slice(&src);
    Ok(parse(&buf))
}

impl RawFileInfo {
    fn load(c: &mut Cursor, rev: u16) -> io::Result<Self> {
        let sz = RawFileInfoStruct::SIZE;
        let p = RawFileInfoStruct::parse;
        let (mut info, from32) = if rev >= 65 {
            (c.read_struct(sz, p)?, false)
        } else if rev >= 64 {
            (read_prev(c, sz, RawFileInfoStruct4::SIZE, p)?, false)
        } else if rev >= 25 {
            (read_prev(c, sz, RawFileInfoStruct3::SIZE, p)?, true)
        } else if rev >= 7 {
            (read_prev(c, sz, RawFileInfoStruct2::SIZE, p)?, true)
        } else {
            (read_prev(c, sz, RawFileInfoStruct1::SIZE, p)?, true)
        };
        let n = info.number_of_virtual_controllers.clamp(0, 64) as usize;
        if from32 {
            for i in 0..n {
                let old = info.virtual_controller_info_ver3[i].clone();
                let new = &mut info.virtual_controller_info_struct[i];
                new.offset = old.offset as i64;
                new.virtual_device_index = old.virtual_device_index;
                new.virtual_device_type = old.virtual_device_type;
            }
        }
        if rev < 65 {
            info.blob_offset = -1;
        }
        let controllers = (0..n)
            .map(|i| {
                let v = &info.virtual_controller_info_struct[i];
                VirtualController {
                    device_type: v.virtual_device_type.into(),
                    device_index: i as i32,
                    offset: v.offset,
                }
            })
            .collect();
        let mut user_labels = Vec::with_capacity(5);
        for _ in 0..5 {
            user_labels.push(c.string()?);
        }
        let computer_name = if rev >= 7 { c.string()? } else { String::new() };
        Ok(Self {
            info,
            controllers,
            user_labels,
            computer_name,
        })
    }
}

/// The file-level metadata of a .raw file.
#[derive(Debug, Clone)]
pub struct RawFilePreamble {
    pub header: FileHeaderStruct,
    pub revision: u16,
    pub sequence: SequenceRow,
    pub autosampler: AutoSamplerConfig,
    pub info: RawFileInfo,
    /// Offset just after the raw file info block (start of the embedded
    /// instrument method, if present).
    pub end_offset: u64,
}

impl RawFilePreamble {
    pub fn load(src: &dyn ByteSource) -> io::Result<Self> {
        let mut c = Cursor::new(src, 0);
        let header = c.read_struct(FileHeaderStruct::SIZE, FileHeaderStruct::parse)?;
        if header.finn_sig != "Finnigan" {
            return Err(io::Error::new(io::ErrorKind::InvalidData, "not a Thermo raw file (bad signature)"));
        }
        let rev = header.file_rev;
        if rev < 25 {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!("legacy LCQ raw file revision {rev} is not supported"),
            ));
        }
        if rev > 66 {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!("raw file revision {rev} is newer than supported (66)"),
            ));
        }
        let sequence = SequenceRow::load(&mut c, rev)?;
        let autosampler = AutoSamplerConfig::load(&mut c, rev)?;
        let info = RawFileInfo::load(&mut c, rev)?;
        Ok(Self {
            header,
            revision: rev,
            sequence,
            autosampler,
            info,
            end_offset: c.pos,
        })
    }
}
