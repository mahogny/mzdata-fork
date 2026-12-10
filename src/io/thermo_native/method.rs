//! The instrument method embedded in a .raw file.
//!
//! When the file info flags an embedded method, a method file follows the
//! raw file info block:
//!
//! - a file header (same layout as the .raw file header, signature "Finnigan"),
//! - the size in bytes of the method container (int32),
//! - the original path of the method file (string),
//! - for method header revision >= 44: a count (int32) and that many
//!   (description, storage name) string pairs,
//! - the method container itself, an OLE compound file. Each top-level
//!   storage holds the method of one device; its stream "Text" is the
//!   human readable method as UTF-16LE text.

use std::io::{self, Read};

use super::bytes::{ByteSource, Cursor};
use super::structs::{FileHeaderStruct, MethodInfoStruct};

/// The method of one device of the acquisition.
#[derive(Debug, Clone, Default)]
pub struct DeviceMethod {
    /// Storage name in the method container.
    pub storage_name: String,
    /// Display name of the device, the storage name when not recorded.
    pub description: String,
    /// The human readable method text, empty if there is none.
    pub text: String,
}

/// The embedded instrument method.
#[derive(Debug, Clone, Default)]
pub struct InstrumentMethod {
    /// Path of the method file at acquisition time.
    pub original_path: String,
    /// The device methods: devices named in the method header first, then any
    /// other device storages of the container.
    pub devices: Vec<DeviceMethod>,
}

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

fn utf16_text(bytes: &[u8]) -> String {
    let units: Vec<u16> = bytes.chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]])).collect();
    String::from_utf16_lossy(&units).trim_matches('\0').to_string()
}

impl InstrumentMethod {
    /// Load the method that starts at `offset`.
    pub fn load(src: &dyn ByteSource, offset: u64) -> io::Result<Self> {
        let mut c = Cursor::new(src, offset);
        let header = c.read_struct(FileHeaderStruct::SIZE, FileHeaderStruct::parse)?;
        if header.finn_sig != "Finnigan" {
            return Err(invalid(format!("no method file header at offset {offset}")));
        }
        let info = c.read_struct(MethodInfoStruct::SIZE, MethodInfoStruct::parse)?;
        let original_path = c.string()?;
        let mut devices = Vec::new();
        if header.file_rev >= 44 {
            let n = c.i32()?;
            if !(0..=1024).contains(&n) {
                return Err(invalid(format!("implausible method device count {n}")));
            }
            for _ in 0..n {
                let description = c.string()?;
                let storage_name = c.string()?;
                devices.push(DeviceMethod {
                    storage_name,
                    description,
                    text: String::new(),
                });
            }
        }
        if info.method_file_size <= 0 {
            return Ok(Self { original_path, devices });
        }
        let container = c.bytes(info.method_file_size as usize)?;
        let mut cf = cfb::CompoundFile::open(io::Cursor::new(container))
            .map_err(|e| invalid(format!("method container: {e}")))?;

        let storages: Vec<String> = cf
            .read_root_storage()
            .filter(|e| e.is_storage())
            .map(|e| e.name().to_string())
            .collect();
        for name in storages {
            if !devices.iter().any(|d| d.storage_name == name) {
                devices.push(DeviceMethod {
                    storage_name: name.clone(),
                    description: name,
                    text: String::new(),
                });
            }
        }
        for dev in devices.iter_mut() {
            let path = format!("/{}/Text", dev.storage_name);
            if cf.is_stream(&path) {
                let mut buf = Vec::new();
                cf.open_stream(&path)?.read_to_end(&mut buf)?;
                dev.text = utf16_text(&buf);
            }
        }
        Ok(Self { original_path, devices })
    }
}
