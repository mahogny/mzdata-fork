//! Reader for legacy SCIEX `.wiff` files (with their `.wiff.scan` data).
//!
//! The format was worked out from the files themselves and checked against
//! the mzML that ProteoWizard writes for them with the vendor library.
//! OpenSXRaw (Apache-2.0, Sigilweaver) documents the container and gave
//! the starting points; its token scheme belongs to a different block
//! layout and does not apply to the files checked here.
//!
//! # Layout
//!
//! The `.wiff` file is a compound file. Per sample (`SampleSubtree/Sample<n>`):
//!
//! - `Idx`: a 32 byte header, then 54 byte records, one per experiment and
//!   cycle in acquisition order (`record = (cycle - 1) * experiments +
//!   experiment - 1`): block offset (`u32`, from the end of the 48 byte
//!   `.wiff.scan` header), block size (`u32`, 0 when not acquired), scan
//!   start time in ms (`f64` at 0x08), total ion current (`f64` at 0x12) and
//!   base peak intensity (`f64` at 0x1a).
//! - `TOFCalibrationData`: the calibration pair $(A, B)$ as `f64` at 32 and
//!   40; `TDCInfo`: the TDC bin width $t$ in ns as `f64` at 32.
//! - `DDERealTimeData`: a 32 byte header, then per cycle one 32 byte slot
//!   for every experiment after the first, starting with the precursor m/z
//!   (`f64`).
//!
//! The method (`MethodSubtree/Method1/DeviceMethod0/Period0/Experiment<n>`)
//! gives per experiment its kind (`ExperimentHeader` `u32` at 176: 1 TOF MS,
//! 5 TOF product ion), the point step (`ExperimentHeaderEx` `u32` at 0x38)
//! and the scan window (`f64` at 0x42 and 0x4a), and the ion source
//! parameters (`IonSourceParamsTable`), whose ion spray voltage sign gives
//! the polarity.
//!
//! Blocks are decoded by [`decode_block`]; m/z values follow
//! [`TofCalibration`]. Spectra are reported as the vendor library reports
//! them: the non-zero points with a zero between separated runs, and scans
//! without signal dropped.
//!
//! # Verified
//!
//! Against ProteoWizard (vendor library) profile mzML of a QSTAR Elite DDA
//! file: all 2235 spectra, with equal point counts and intensities, m/z
//! within 0.005 ppm, scan start times, MS levels and all 108 precursor m/z.
//!
//! # Not supported or not known
//!
//! - files without TOF calibration (triple quadrupole and QTRAP data,
//!   including MRM); experiment kinds other than 1 and 5 are skipped;
//! - methods with more than one period; files with more than one sample are
//!   read, but later samples have not been checked;
//! - the isolation width, the collision energy and the precursor charge;
//! - negative polarity (only positive ion spray voltages have been seen);
//! - the instrument model;
//! - `.wiff2` files.
pub mod wiff;
mod reader;

pub use reader::{is_sciex_wiff, SciexReader, SciexReaderType};
pub use wiff::{decode_block, Block, Experiment, ExperimentKind, IdxRecord, TofCalibration, WiffFile, WiffSample};
