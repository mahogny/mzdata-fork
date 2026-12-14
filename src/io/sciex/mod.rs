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
//!   40, then (TripleTOF and ZenoTOF) a `u32` count at 52 and 20 byte
//!   entries from 56, one $(A, B)$ per record, used when the count equals
//!   the number of records; `TDCInfo`: the TDC bin width $t$ in ns as `f64`
//!   at 32.
//! - `DDERealTimeData`: a 32 byte header, then per cycle one 32 byte slot
//!   for every experiment after the first, starting with the precursor m/z
//!   (`f64`).
//!
//! The method (`MethodSubtree/Method1/DeviceMethod0/Period0/Experiment<n>`)
//! gives per experiment its kind (`ExperimentHeader` `u16` at 122: 8 TOF MS,
//! 9 TOF product ion), the point step (`ExperimentHeaderEx` `u32` at 0x38)
//! and the scan window (`f64` at 0x42 and 0x4a), the compound dependent
//! parameters (`MassRangeEx`, or `MassRange0/CompoundDepParams` on the
//! QSTAR) with the collision energy `CE`, and the ion source parameters
//! (`IonSourceParamsTable`), whose ion spray voltage sign gives the
//! polarity. The `u16` at `ExperimentHeader` offset 58 follows the isolation
//! width of data dependent scans (0: $\pm 1$, 1: $\pm 0.5$; the meaning of
//! the field is not known). SWATH windows are in `DeviceMethod0/SWATHMethod`.
//!
//! Blocks are decoded by [`decode_block`]; m/z values follow
//! [`TofCalibration`]. Spectra are reported as the vendor library reports
//! them: the non-zero points with a zero between separated runs, and scans
//! without signal dropped. The TIC and base peak chromatograms come from the
//! `Idx` summary fields, one point per record of the complete cycles.
//!
//! # Verified
//!
//! Against ProteoWizard (vendor library) profile mzML: every spectrum, with
//! equal point counts and intensities, scan start times, MS levels,
//! polarity, precursor m/z, isolation windows, activation, and both
//! chromatograms, for
//!
//! | instrument | acquisition | spectra | worst m/z error |
//! |---|---|---|---|
//! | QSTAR Elite | DDA | 2235 | 0.005 ppm |
//! | TripleTOF 5600 | DDA | 6268 | 0.0001 ppm |
//! | TripleTOF 6600 | DDA | 23402 | 0.0001 ppm |
//! | ZenoTOF 7600 | SWATH | 33195 | 0.0001 ppm |
//! | ZenoTOF 7600 | DDA (EAD method) | 5905 | 0.0002 ppm |
//!
//! # Not supported or not known
//!
//! - files without TOF calibration (triple quadrupole and QTRAP data,
//!   including MRM); experiment kinds other than 8 and 9 are skipped;
//! - methods with more than one period; files with more than one sample are
//!   read, but later samples have not been checked;
//! - the precursor charge, rolling collision energy, and isolation width
//!   codes other than 0 and 1;
//! - negative polarity (only positive ion spray voltages have been seen);
//! - the instrument model;
//! - `.wiff2` files. Their `.wiff.scan` blocks use the same token language
//!   (behind a protobuf preamble holding the calibration pair), but scan
//!   times, MS levels, precursors and the m/z constants are in the `.wiff2`
//!   file, an encrypted SQLite database.
pub mod wiff;
mod reader;

pub use reader::{is_sciex_wiff, SciexReader, SciexReaderType};
pub use wiff::{decode_block, Block, Experiment, ExperimentKind, IdxRecord, TofCalibration, WiffFile, WiffSample};
