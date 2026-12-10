//! Collect distinct filter strings from the .NET backend together with the
//! native scan event that produced them (for designing the native filter
//! string formatter).
//!
//! Usage: thermo_native_filters <file.raw> [max_scans]
use mzdata::io::thermo_native::raw::RawFile;
use mzdata::io::ThermoRawReader;
use mzdata::params::ParamDescribed;
use mzdata::prelude::*;

fn main() -> std::io::Result<()> {
    let mut args = std::env::args().skip(1);
    let path = args.next().unwrap();
    let max: usize = args.next().map(|s| s.parse().unwrap()).unwrap_or(usize::MAX);
    let raw = RawFile::open_path(&path)?;
    let mut reference = ThermoRawReader::open_path(&path)?;
    reference.set_detail_level(mzdata::io::DetailLevel::MetadataOnly);
    let mut seen = std::collections::HashSet::new();
    for i in 0..raw.num_scans().min(max) {
        let spec = reference.get_spectrum_by_index(i).unwrap();
        let ev = spec.acquisition().first_scan().unwrap();
        let filter = ev.get_param_by_name("filter string").map(|p| p.value.to_string()).unwrap_or_default();
        // key on the structure: replace numbers
        let key: String = filter.chars().map(|c| if c.is_ascii_digit() { '9' } else { c }).collect();
        if !seen.insert(key) {
            continue;
        }
        let scan = raw.first_scan() + i as i32;
        let e = raw.scan_event(scan)?;
        println!("FILTER {filter}");
        println!("  info {:?}", e.info);
        for r in &e.reactions {
            println!("  reaction {:?} act={} multi={}", r, r.activation_type(), r.multiple_activation());
        }
        println!("  ranges {:?} srcfrag {:?} srcfrag_ranges {:?} name {:?}", e.mass_ranges, e.source_fragmentations, e.source_fragmentation_mass_ranges, e.name);
        let idx = raw.scan_index(scan)?;
        println!("  index low {} high {} layout {}", idx.low_mass, idx.high_mass, idx.packet_layout());
    }
    Ok(())
}
