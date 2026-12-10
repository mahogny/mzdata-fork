//! Print the device methods embedded in a Thermo .raw file.
use mzdata::io::thermo_native::raw::RawFile;

fn main() -> std::io::Result<()> {
    for path in std::env::args().skip(1) {
        let raw = RawFile::open_path(&path)?;
        match raw.instrument_method()? {
            None => println!("{path}: no embedded method"),
            Some(m) => {
                println!("{path}: original path {:?}", m.original_path);
                for d in m.devices {
                    println!("  {:?} ({:?}): {} chars", d.description, d.storage_name, d.text.chars().count());
                }
            }
        }
    }
    Ok(())
}
