//! Reader for Shimadzu LabSolutions `.lcd` files.
//!
//! The format was worked out from the files themselves and checked against
//! the mzML that ProteoWizard and LabSolutions (through the vendor library)
//! write for them.
//!
//! Supported:
//!
//! - Q-TOF (`QTFL RawData`, LCMS-9030 and similar): profile and centroid
//!   spectra with the stored time of flight calibration and mass
//!   correction, MS level, polarity, scan window, retention time and the
//!   DDA precursor m/z. Profile spectra are read by default; set
//!   [`ShimadzuReaderType::centroided`] for the instrument's centroids.
//! - Triple quadrupole (`TLM Raw Data`, LCMS-8030/8040/8050/8060): MRM
//!   transitions as selected reaction monitoring chromatograms, named as
//!   ProteoWizard names them (event, segment, collision energy), and a
//!   total ion current chromatogram of the stored MRM intensities.
//!
//! Not supported, or not known:
//!
//! - triple quadrupole scan events (Q3 scan, product ion scan and the
//!   like), which are skipped with a warning, and the polarity of MRM
//!   transitions;
//! - the collision energy of Q-TOF MS/MS scans;
//! - single quadrupole (LCMS-2020), IT-TOF and GC-MS (`.qgd`) data;
//! - UV and other detector traces.
//!
//! Known differences from the vendor library: its precursor m/z of DDA
//! scans can differ from the stored value by up to $10^{-4}$, ProteoWizard's
//! total ion current of triple quadrupole data is smoothed, and some older
//! ProteoWizard versions report transformed MRM intensities; this reader
//! reports the stored values. Profile and centroid m/z values are not
//! rounded (ProteoWizard rounds to 4 decimals, LabSolutions to 9).
//!
//! Verified against vendor mzML: Q-TOF profile and centroid points of an
//! LCMS-9030 file (ProteoWizard, all equal), Q-TOF centroids of three
//! LabSolutions exports (all within the 9 decimal rounding, intensities
//! equal), and all 143 MRM chromatograms of an LCMS-8050 file
//! (ProteoWizard). Not verified against a reference: profile spectra of
//! the LabSolutions files (decoded, aligned with the stored centroids),
//! and the collision energies of LCMS-8060 files, which are reported with
//! the stored sign (negative values occur; LabSolutions writes collision
//! energies of positive ions as negative voltages, so the sign probably
//! follows the polarity). Some profile skip words of intense MS/MS scans
//! carry an extra value in bits 8 to 22 whose meaning is not known; it is
//! dropped.
pub mod lcd;
mod reader;

pub use lcd::{LcdFile, QtofData, QtofEvent, TlmChannel, TlmData, TlmEvent, TofCalibration};
pub use reader::{is_shimadzu_lcd, ShimadzuReader, ShimadzuReaderType};
