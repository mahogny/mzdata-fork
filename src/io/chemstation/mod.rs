//! Reader for Agilent ChemStation MSD data files: GC/MSD `DATA.MS` and
//! `dataSim.ms`, and LC/MSD `MSD1.MS` (to `MSD4.MS`).
//!
//! The format was worked out from the files themselves and checked against
//! the ANDI (netCDF) files ChemStation exports, the TIC MassHunter exports,
//! and the MassHunter (`AcqData`) copy of the same GC/MSD run.
//!
//! Supported: scan and SIM records of GC/MSD (5973 to 5977) and LC/MSD
//! single quadrupoles, from a `.D` directory (all data files merged in
//! retention time order) or a single file, with the stored total ion current
//! per scan and as a chromatogram.
//!
//! The file stores m/z in steps of 0.05 and abundances with a 14 bit
//! mantissa, so values are those quantized ones. Not known, and not
//! reported: the ion polarity (LC/MSD negative mode files were not
//! available), the scan range of each scan, and the meaning of three words
//! at the end of each record. Diode array and other detector files
//! (`*.ch`, `*.uv`) are not read.
pub mod ms;
mod reader;

pub use ms::{MsFile, MsKind, MsRecord};
pub use reader::{is_chemstation, ChemStationReader, ChemStationReaderType};
