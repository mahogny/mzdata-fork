//! A pure Rust reader for Agilent MassHunter `.d` directories (TOF, Q-TOF
//! and triple quadrupole data in `AcqData/MSScan.bin`, `MSProfile.bin` and
//! `MSPeak.bin`).
//!
//! **Requires the `agilent` feature**
//!
//! The scan record layout is read from the `MSScan.xsd` schema stored in
//! each directory rather than assumed, and each group of spectrum blocks is
//! matched to the payload file it fills. Flight times of TOF instruments
//! are converted with the per-scan mass calibration (`MSMassCal.bin`) when
//! present, otherwise with `DefaultMassCal.xml`.
//!
//! GC/MSD data written by MassHunter GC-MS (64 bit m/z and abundance peak
//! blocks) are read too; they were checked against the ChemStation
//! `data.ms` copy of the same run (see the `chemstation` module): equal
//! scans and points, m/z and abundances equal after ChemStation's
//! quantization.
//!
//! Ion mobility (IM-QTOF, 6560) runs are read as one spectrum per frame
//! and drift bin, with the drift time (see the `ims` module source);
//! checked against ProteoWizard on its three IM-QTOF test files (all 8377
//! drift bin spectra identical at 32 bit float precision). For those, the
//! collision energy is reported only when the frame method fixes it, and
//! no isolation window is reported for all-ions MS2 frames (ProteoWizard
//! derives one from the observed m/z range).
//!
//! Not supported: chromatograms other than TIC and base peak, UV/DAD
//! signals, and the total frame spectra of ion mobility runs.
pub mod calibration;
mod ims;
pub mod payload;
mod reader;
mod scan;
mod xml;

pub use reader::{is_agilent_d, AgilentFile, AgilentReader, AgilentReaderType, Device, PayloadFile};
pub use scan::{ScanRecord, SpectrumBlock};
