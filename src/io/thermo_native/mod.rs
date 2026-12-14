//! Pure-Rust reader for Thermo RAW files (feature `thermo_native`).
//!
//! Does not need the .NET runtime or Thermo's RawFileReader library, so it
//! also works on targets such as WebAssembly.
//!
//! When this feature is enabled, [`MZReader`](crate::io::MZReader) opens
//! Thermo RAW files with [`ThermoNativeReader`], even if the `thermo` feature
//! is enabled too. The .NET backend then remains available directly as
//! `ThermoRawReader` (feature `thermo`), for comparison.
//!
//! ```no_run
//! use mzdata::prelude::*;
//! use mzdata::io::thermo_native::ThermoNativeReader;
//!
//! # fn main() -> std::io::Result<()> {
//! let mut reader = ThermoNativeReader::open_path("./test/data/small.RAW")?;
//! let scan = reader.get_spectrum_by_index(0).unwrap();
//! assert_eq!(scan.index(), 0);
//! #    Ok(())
//! # }
//! ```
pub mod bytes;
pub mod centroid;
pub mod device;
pub mod file;
pub mod filter;
pub mod legacy;
pub mod method;
#[path = "../thermo/instruments.rs"]
mod instruments;
pub mod packets;
pub mod raw;
mod reader;
pub mod structs;

pub use bytes::{ByteSource, Cursor};
pub use file::{DeviceType, RawFilePreamble, VirtualController};
pub use reader::{MassAnalyzer, ThermoNativeReader, ThermoNativeReaderType};

#[cfg(feature = "async_partial")]
mod async_reader;
#[cfg(feature = "async_partial")]
pub use async_reader::{
    ThermoNativeReader as AsyncThermoNativeReader, ThermoNativeReaderType as AsyncThermoNativeReaderType,
};

/// Check whether a buffer starts with the Thermo RAW file signature: a
/// UTF-16 "Finnigan" at code units 1 to 8.
pub fn is_thermo_raw_prefix(buffer: &[u8]) -> bool {
    if buffer.len() < 18 {
        return false;
    }
    let units: Vec<u16> = buffer[2..18].chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]])).collect();
    String::from_utf16_lossy(&units) == "Finnigan"
}
