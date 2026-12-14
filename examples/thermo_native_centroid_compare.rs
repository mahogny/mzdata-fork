//! Compare the native Thermo reader with the .NET RawFileReader backend when
//! both are asked to centroid profile spectra ("vendor centroiding"), and
//! tally the outcome per packet layout.
//!
//! Usage: thermo_native_centroid_compare <file.raw> [max_scans]
//! Requires features `thermo` and `thermo_native`.
//!
//! A spectrum is "identical" when the signal continuity, the peak count, every
//! m/z (bitwise f64) and every intensity (bitwise f32) agree.
use std::collections::BTreeMap;

use mzdata::io::thermo_native::raw::RawFile;
use mzdata::io::thermo_native::ThermoNativeReader;
use mzdata::io::ThermoRawReader;
use mzdata::prelude::*;
use mzdata::spectrum::MultiLayerSpectrum;

#[derive(Default, Debug)]
struct Tally {
    scans: usize,
    profile_scans: usize,
    reference_empty: usize,
    native_empty: usize,
    identical: usize,
    continuity_differs: usize,
    count_differs: usize,
    values_differ: usize,
}

fn peaks(s: &MultiLayerSpectrum) -> Vec<(f64, f32)> {
    if let Some(p) = &s.peaks {
        p.iter().map(|p| (p.mz, p.intensity)).collect()
    } else if let Some(a) = &s.arrays {
        let mz = a.mzs().map(|v| v.to_vec()).unwrap_or_default();
        let it = a.intensities().map(|v| v.to_vec()).unwrap_or_default();
        mz.into_iter().zip(it).collect()
    } else {
        Vec::new()
    }
}

fn main() -> std::io::Result<()> {
    let mut args = std::env::args().skip(1);
    let path = args.next().expect("usage: thermo_native_centroid_compare <file.raw> [max_scans]");
    let max: usize = args.next().map(|s| s.parse().unwrap()).unwrap_or(usize::MAX);

    let raw = RawFile::open_path(&path)?;
    let mut reference = ThermoRawReader::open_path(&path)?;
    reference.set_centroiding(true);
    let mut native = ThermoNativeReader::open_path(&path)?;
    native.set_centroiding(true);

    let first = raw.ms().and_then(|d| d.ms.as_ref()).map(|m| m.scan_index.as_slice()).unwrap_or(&[]);
    let n = reference.len().min(max);
    let mut tally: BTreeMap<u32, Tally> = BTreeMap::new();
    let mut examples = 0;
    for i in 0..n {
        let layout = first.get(i).map(|e| e.packet_layout()).unwrap_or(u32::MAX);
        let profile = !raw.is_centroid_scan(i as i32 + raw.first_scan())?;
        let t = tally.entry(layout).or_default();
        t.scans += 1;
        if profile {
            t.profile_scans += 1;
        }
        let r = reference.get_spectrum_by_index(i).expect("reference spectrum");
        let s = native.get_spectrum_by_index(i).expect("native spectrum");
        let (pr, pn) = (peaks(&r), peaks(&s));
        if pr.is_empty() {
            t.reference_empty += 1;
        }
        if pn.is_empty() {
            t.native_empty += 1;
        }
        let same_cont = r.signal_continuity() == s.signal_continuity()
            || (pr.is_empty() && pn.is_empty());
        if !same_cont {
            t.continuity_differs += 1;
        } else if pr.len() != pn.len() {
            t.count_differs += 1;
        } else if pr.iter().zip(&pn).any(|(a, b)| a.0.to_bits() != b.0.to_bits() || a.1.to_bits() != b.1.to_bits()) {
            t.values_differ += 1;
        } else {
            t.identical += 1;
            continue;
        }
        if examples < 5 {
            examples += 1;
            println!(
                "index {i} layout {layout} profile {profile}: reference {:?} {} peaks, native {:?} {} peaks",
                r.signal_continuity(),
                pr.len(),
                s.signal_continuity(),
                pn.len()
            );
        }
    }
    println!("file {path}");
    for (layout, t) in &tally {
        println!("layout {layout}: {t:?}");
    }
    Ok(())
}
