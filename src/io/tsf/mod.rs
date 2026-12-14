//! A pure Rust reader for Bruker TSF data (`.d` directories with
//! `analysis.tsf` and `analysis.tsf_bin`), as written by timsTOF instruments
//! without ion mobility separation, e.g. the timsTOF fleX in MALDI or ESI
//! mode.
//!
//! **Requires the `bruker_tsf` feature**
//!
//! Line and profile spectra and both known m/z calibration models are
//! decoded; on ProteoWizard's TSF test data (converted with Bruker's TIMS SDK)
//! every m/z and intensity is identical at 32 bit float precision.
pub mod calibration;
mod reader;

pub use reader::{is_tsf, TsfFile, TsfFrame, TsfMsMsInfo, TsfReader, TsfReaderType};
