//! Reader for Bruker BAF data (`analysis.baf` in a `.d` directory), as
//! written by otofControl (impact, maXis, compact, micrOTOF) and
//! apexControl/ftmsControl (apex, solariX).
//!
//! The format was worked out from the files themselves and checked against
//! Bruker's own conversions: the `analysis.sqlite` cache Baf2Sql writes next
//! to the data, and a ProteoWizard mzML made with Baf2Sql.
//!
//! Supported: line (centroid) spectra, profile spectra stored as raw f32
//! (FT-ICR), MS/MS precursors, polarity, scan range, and the time-of-flight
//! (with or without the polynomial second stage) and linear FT-ICR m/z
//! calibrations. Checked:
//!
//! - an impact II run with its Baf2Sql cache (7976 spectra): retention
//!   times, segments, parents, precursor m/z, acquisition keys and all
//!   cached variables are identical, and the line intensities give the
//!   cached sum and maximum of every spectrum exactly; the cached precursor
//!   m/z of 6526 of 6587 MS/MS spectra equals the computed m/z of a line of
//!   the parent spectrum at f32 precision, the rest are within one f32 step;
//! - an apex-Qe FT-ICR spectrum against ProteoWizard: all 433465 profile
//!   points identical in m/z and intensity at f32 precision;
//! - a solariX XR FT-ICR (ECD) spectrum against ProteoWizard: all 2500 line
//!   points identical;
//! - a timsTOF Pro run without TIMS (6944 spectra, the time-of-flight
//!   calibration without a shift term, f32 line indices) against a
//!   ProteoWizard/Baf2Sql mzML: intensities identical, 2602940 of 2603477
//!   m/z identical at f32 precision and the rest one f32 step apart (the
//!   64 bit m/z agree to $10^{-10}$ relative);
//! - an impact run against a CompassXport mzML: likewise one f32 step at
//!   most;
//! - with the two-stage time-of-flight calibration: a maXis run (4858
//!   spectra) against a ProteoWizard/Baf2Sql mzML, all 1110865 m/z equal to
//!   64 bit rounding ($1.1 \cdot 10^{-15}$ relative), and a micrOTOF-Q run
//!   against another, all 70357 m/z identical at f32 precision (the
//!   reference stores f32); the per-spectrum and reference calibrations of
//!   four runs are identical to those in their Baf2Sql caches.
//!
//! Recalibration: when the `.d` directory has a `calibration.sqlite`
//! (written by DataAnalysis), its latest state is applied by default, as
//! Bruker's converters do (see [`recalibration`]); set
//! [`BafOptions::apply_recalibration`] to `false` to get the calibration
//! recorded at acquisition. Checked against a ProteoWizard/Baf2Sql mzML of
//! a run with one state (all comparable m/z identical at f32 precision) and
//! of a run with four (2871564 of 3192962 m/z identical at f32 precision,
//! the rest one f32 step apart). A recalibration that DataAnalysis may keep
//! in `analysis.0.result_c` is not read: runs with only that file differ
//! from Bruker's output by a few ppm.
//!
//! Line spectra come in three layouts (f32 or f64 indices and
//! intensities, with or without a third array), told apart by the array
//! offsets in their sub-header.
//!
//! Not supported: compressed profile spectra (newer TOF instruments; the
//! line spectrum is read instead), and calibration modes not listed above:
//! FT-ICR modes other than linear, and time-of-flight calibrations with
//! the unknown term non-zero. Also not read: the extra
//! line arrays (peak widths, areas, signal to
//! noise). The meaning of the activation (always collision induced in the
//! data seen) is not recorded in a field that was identified, so none is
//! reported.
pub mod file;
mod reader;
pub mod recalibration;

pub use file::{AcquisitionKey, BafFile, BafOptions, Calibration, MzCorrection, Recalibration, SpectrumRecord, TofReference, VarDef, VarKind, VarValue};
pub use reader::{is_baf, BafReader, BafReaderType};
