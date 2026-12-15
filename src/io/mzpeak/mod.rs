//! HUPO-PSI mzPeak mass spectra, wavelength spectra, and chromatograms.
//!
//! Read a packed or unpacked archive with `MzPeakReader` or
//! `MZReader::open_path`. The reader handles point tables and uncompressed,
//! delta, Numpress, and grid chunks. The writer emits a stored ZIP archive with
//! point-layout or lossless chunk-layout Parquet tables. Choose the chunk
//! layout with `MzPeakWriter::with_layout`. Deconvoluted peak lists include
//! m/z, intensity, and charge. Both preserve auxiliary arrays and imaging scan
//! coordinates. Wavelength spectra follow the mass spectra in reader order. Use `MzPeakWriter::write_chromatogram` to
//! include chromatograms, and finish the writer to publish the archive.
mod archive;
mod auxiliary;
mod metadata;
mod reader;
mod writer;

pub use reader::{MzPeakReader, MzPeakReaderType};
pub use writer::{MzPeakLayout, MzPeakWriter};

use std::io;

fn invalid(error: impl Into<Box<dyn std::error::Error + Send + Sync>>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, error)
}

const INDEX: &str = "mzpeak_index.json";

#[cfg(test)]
mod tests;
