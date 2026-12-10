//! Print the file revision, instrument model and a histogram of packet
//! layouts of Thermo RAW files (quick census for test data selection).
//!
//! Usage: thermo_native_layouts <file.raw>...
use mzdata::io::thermo_native::raw::RawFile;

fn main() {
    for path in std::env::args().skip(1) {
        match RawFile::open_path(&path) {
            Ok(raw) => {
                let mut hist = std::collections::BTreeMap::<u32, usize>::new();
                let mut model = String::new();
                if let Some(d) = raw.ms() {
                    model = d.instrument.model.clone();
                    for e in d.ms.as_ref().map(|m| m.scan_index.as_slice()).unwrap_or(&[]) {
                        *hist.entry(e.packet_layout()).or_default() += 1;
                    }
                }
                println!("{path}\trev={}\tmodel={model}\tscans={}\tlayouts={hist:?}", raw.preamble.revision, raw.num_scans());
            }
            Err(e) => println!("{path}\tERROR {e}"),
        }
    }
}
