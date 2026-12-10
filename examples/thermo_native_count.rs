//! Open Thermo .raw files with the native reader and count spectra by MS level.
use mzdata::io::thermo_native::ThermoNativeReader;
use mzdata::prelude::*;

fn main() -> std::io::Result<()> {
    for path in std::env::args().skip(1) {
        let reader = ThermoNativeReader::open_path(&path)?;
        let mut levels = std::collections::BTreeMap::new();
        for s in reader {
            *levels.entry(s.ms_level()).or_insert(0usize) += 1;
        }
        println!("{path}: {levels:?}");
    }
    Ok(())
}
