//! Reader for Waters MassLynx `.raw` directories.
//!
//! The format was worked out from the files themselves and checked against
//! the mzML that ProteoWizard (through the vendor library) writes for them.
//!
//! Supported: scan, daughter, TOF and MSe functions with 6, 8 and 12 byte
//! records, T0 and T1 calibration, lock mass corrected data, MRM functions
//! with 4 byte intensity words as selected reaction monitoring
//! chromatograms, and analog channels (`_CHROMS.INF`) as chromatograms.
//!
//! Ion mobility functions (HDMS, HDMSe, HDDDA, HDMRM, SONAR) are read
//! summed over drift time, from the `.DAT` copy of each scan that is
//! stored next to the per drift bin data. They carry ids of the form
//! `merged=N function=F block=S` (as ProteoWizard names spectra combined
//! over drift time) and a user parameter saying they are summed. Checked
//! against ProteoWizard's per drift bin spectra of its four ion mobility
//! test files, summed per m/z: equal points and equal intensities, m/z
//! within 2 units in the last place at 32 bit float precision.
//!
//! Not supported: the per drift bin data (the compressed `.cdt` files),
//! diode array functions, MRM functions with 2 byte values (older Xevo
//! TQ instruments), and the DDA index (`_dda.inf`).
pub mod raw;
mod reader;

pub use raw::{
    AnalogChannel, Calibration, CalibrationKind, FunctionData, FunctionInfo, ScanEntry, ScanStats, SpectrumKind,
    WatersRaw,
};
pub use reader::{is_waters_raw, WatersReader, WatersReaderType};
