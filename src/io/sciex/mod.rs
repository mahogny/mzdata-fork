//! Readers for SCIEX `.wiff` and `.wiff2` files with their `.wiff.scan` data.
//!
//! The legacy format was worked out from the files themselves and checked against
//! the mzML that ProteoWizard writes for them with the vendor library.
//! OpenSXRaw (Apache-2.0, Sigilweaver) documents the container and gave
//! the starting points; its token scheme belongs to a different block
//! layout and does not apply to the files checked here.
//!
//! # Legacy WIFF layout
//!
//! The `.wiff` file is a compound file. Per sample (`SampleSubtree/Sample<n>`):
//!
//! - `Idx`: a 32 byte header, then 54 byte records, one per experiment and
//!   cycle in acquisition order (`record = (cycle - 1) * experiments +
//!   experiment - 1`): block offset (`u32`, relative to the sample data), block size (`u32`, 0 when not acquired), scan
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
//! # WIFF2 layout
//!
//! The SQLite index uses AES-128-OFB on each page. The 16-byte IV is the
//! 1-based page number in little-endian order followed by the page's 12
//! reserved bytes. Bytes 16 through 23 on page one are stored in the clear
//! and are left unchanged when decoding the page.
//!
//! The SQLite scan index gives the byte offsets, sizes, retention times and
//! per-scan calibration. A TOF scan block starts with a varint-delimited
//! protobuf message and four `ff` bytes before the same bin tokens used in
//! legacy WIFF. The WIFF2 profile includes an extra zero on each side of the
//! signal. The experiment's bin-summing factor sets the point spacing.
//!
//! WIFF2 supports TOF MS and TOF MS/MS including scheduled MRM-HR, quadrupole
//! product-ion profiles, and SIM and nominal-mass MRM chromatograms. Product-ion profiles use a piecewise
//! m/z grid and nibble-coded counts and skips. Targeted scan blocks store one
//! little-endian float intensity per transition, in SQLite mass-range order.
//! The Basic Quant and AdvQuant_MQ4_CO_BDR training archives contain 22 and 45
//! injections. Vendor exports from their matching legacy WIFF files agree for
//! 775 transition chromatograms. Each WIFF2 sample has a TIC and BPC. Use
//! `TIC` and `BPC` for the first sample and `TIC sample=2` and `BPC sample=2`
//! for the second, for example. A synthetic archive exercised offsets above
//! 4 GiB.
//!
//! # Analyst SIM and MRM
//!
//! The scan companion starts with a 20-byte file header and a 24-byte sample
//! header. Subsequent samples start with their own 24-byte header after the
//! previous sample's indexed data. Legacy experiment type 1 is SIM. Its
//! transition values are little-endian floats in mass-range order.
//!
//! Legacy experiment type 4 provides transition chromatograms. MassRangeEx
//! holds Q1, Q3, transition names, and collision energies. Scan blocks hold
//! little-endian float intensities with negative counts for zero runs.
//! Device streams can supply pressure and flow-rate traces.
//!
//! # Legacy WIFF limitations
//!
//! - non-TOF scan spectra such as QTRAP product-ion scans;
//! - methods with more than one period; files with more than one sample are
//!   read, but later samples have not been checked;
//! - the precursor charge, rolling collision energy, and isolation width
//!   codes other than 0 and 1;
//! - negative polarity (only positive ion spray voltages have been seen);
//! - the instrument model;
mod grid;
mod mrm;
pub mod wiff;
mod wiff2;
mod reader;

pub use wiff2::is_wiff2;
pub use reader::{is_sciex_wiff, SciexReader, SciexReaderType};
pub use wiff::{decode_block, Block, Experiment, ExperimentKind, IdxRecord, TofCalibration, WiffFile, WiffSample};
