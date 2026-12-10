//! Debug dump of a Thermo RAW file using the native reader.
use mzdata::io::thermo_native::{bytes::FileSource, device::Device, RawFilePreamble};

fn main() -> std::io::Result<()> {
    let path = std::env::args().nth(1).expect("usage: thermo_native_dump <file.raw>");
    let src = FileSource::open(&path)?;
    let pre = RawFilePreamble::load(&src)?;
    println!("revision {} inst {:?}", pre.revision, pre.sequence.inst);
    for c in &pre.info.controllers {
        let d = Device::load(&src, c, pre.revision)?;
        let rh = &d.run_header.s;
        println!("device {:?} @{} model {:?} name {:?} serial {:?} sw {:?}", c.device_type, c.offset, d.instrument.model, d.instrument.name, d.instrument.serial_number, d.instrument.software_version);
        println!("  spectra {}..{} rt {:.3}..{:.3} packet_pos {} spect_pos {} trailer_extra_pos {} n_trailer_extra {} n_trailer_events {} n_status {} n_err {}",
            rh.first_spectrum, rh.last_spectrum, rh.start_time, rh.end_time, rh.packet_pos, rh.spect_pos, rh.trailer_extra_pos, rh.num_trailer_extra, rh.num_trailer_scan_events, rh.num_status_log, rh.num_error_log);
        if let Some(ms) = &d.ms {
            println!("  segments {:?}", ms.segments.iter().map(|s| s.len()).collect::<Vec<_>>());
            println!("  trailer extra labels: {:?}", ms.trailer_extra.descriptors.items.iter().map(|d| d.label.as_str()).collect::<Vec<_>>());
            for (i, e) in ms.scan_index.iter().take(5).enumerate() {
                println!("  scan {} {:?}", i + 1, e);
            }
            if let Some(e) = ms.trailer_scan_events.get(1) {
                println!("  trailer event 2: order {} reactions {:?} ranges {:?}", e.info.ms_order, e.reactions, e.mass_ranges);
            }
            if ms.trailer_extra.count > 1 {
                let r = ms.trailer_extra.record(&src, 1)?;
                for (d, v) in ms.trailer_extra.descriptors.items.iter().zip(r) {
                    println!("    {} = {}", d.label, v);
                }
            }
        }
    }
    Ok(())
}
