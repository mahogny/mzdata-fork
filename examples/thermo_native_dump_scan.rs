//! Print the scan event and trailer of one scan (debugging aid).
use mzdata::io::thermo_native::raw::RawFile;
fn main() -> std::io::Result<()> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let raw = RawFile::open_path(&a[0])?;
    let scan: i32 = a[1].parse().unwrap();
    println!("{:?}", raw.scan_index(scan)?);
    let ev = raw.scan_event(scan)?;
    println!("info {:?}", ev.info);
    for r in &ev.reactions {
        println!("reaction {:?} type {} multiple {}", r, r.activation_type(), r.multiple_activation());
    }
    println!("source frags {:?}", ev.source_fragmentations);
    for t in raw.trailer_extra(scan)? {
        println!("  {} = {}", t.label, t.text);
    }
    Ok(())
}
