//! Compare spectrum and file metadata of the native Thermo reader with the
//! .NET RawFileReader backend.
//!
//! Usage: thermo_native_meta_compare <file.raw> [max_scans]
//! Requires features `thermo` and `thermo_native`.
use std::collections::BTreeMap;

use mzdata::io::thermo_native::ThermoNativeReader;
use mzdata::io::ThermoRawReader;
use mzdata::params::ParamDescribed;
use mzdata::prelude::*;

#[derive(Default)]
struct Tally {
    mismatches: BTreeMap<&'static str, (usize, Vec<String>)>,
}

impl Tally {
    fn check(&mut self, what: &'static str, scan: usize, a: String, b: String) {
        if a != b {
            let e = self.mismatches.entry(what).or_default();
            e.0 += 1;
            if e.1.len() < 3 {
                e.1.push(format!("    index {scan}\n      native:    {a}\n      reference: {b}"));
            }
        }
    }
}

fn params_without(ps: &[mzdata::Param], skip: &[&str]) -> String {
    let v: Vec<String> = ps
        .iter()
        .filter(|p| !skip.contains(&p.name.as_str()))
        .map(|p| {
            if p.name == "customization" {
                // long method texts: compare by length and hash
                use std::hash::{Hash, Hasher};
                let text = p.value.to_string();
                let mut h = std::collections::hash_map::DefaultHasher::new();
                text.hash(&mut h);
                return format!("customization=(len {}, hash {:016x})", text.len(), h.finish());
            }
            format!("{}={}{}", p.name, p.value, if p.unit == mzdata::params::Unit::Unknown { String::new() } else { format!(" {:?}", p.unit) })
        })
        .collect();
    v.join("; ")
}

fn main() -> std::io::Result<()> {
    let mut args = std::env::args().skip(1);
    let path = args.next().expect("usage: thermo_native_meta_compare <file.raw> [max_scans]");
    let max: usize = args.next().map(|s| s.parse().unwrap()).unwrap_or(usize::MAX);

    let mut native = ThermoNativeReader::open_path(&path)?;
    let mut reference = ThermoRawReader::open_path(&path)?;
    native.set_detail_level(mzdata::io::DetailLevel::MetadataOnly);
    reference.set_detail_level(mzdata::io::DetailLevel::MetadataOnly);

    let mut t = Tally::default();
    // File level
    t.check("file description", 0, format!("{:?}", native.file_description()), format!("{:?}", reference.file_description()));
    t.check("softwares", 0, format!("{:?}", native.softwares()), format!("{:?}", reference.softwares()));
    t.check("samples", 0, format!("{:?}", native.samples()), format!("{:?}", reference.samples()));
    t.check(
        "run start time",
        0,
        format!("{:?}", native.run_description().and_then(|r| r.start_time)),
        format!("{:?}", reference.run_description().and_then(|r| r.start_time)),
    );
    let configs = |r: &std::collections::HashMap<u32, mzdata::meta::InstrumentConfiguration>| {
        let mut ks: Vec<_> = r.keys().copied().collect();
        ks.sort();
        ks.iter()
            .map(|k| {
                let c = &r[k];
                format!(
                    "{k}: [{}] components {:?}",
                    params_without(c.params(), &[]),
                    c.components.iter().map(|x| (x.component_type, params_without(x.params(), &[]))).collect::<Vec<_>>()
                )
            })
            .collect::<Vec<_>>()
            .join(" | ")
    };
    t.check("instrument configurations", 0, configs(native.instrument_configurations()), configs(reference.instrument_configurations()));
    for (i, name) in ["TIC", "BPC"].iter().enumerate() {
        let a = native.get_chromatogram_by_index(i).unwrap();
        let b = reference.get_chromatogram_by_index(i).unwrap();
        let (at, ai) = (a.time().unwrap().to_vec(), a.intensity().unwrap().to_vec());
        let (bt, bi) = (b.time().unwrap().to_vec(), b.intensity().unwrap().to_vec());
        t.check(if *name == "TIC" { "TIC" } else { "BPC" }, 0, format!("n={} {:?}", at.len(), &ai[..ai.len().min(5)]), format!("n={} {:?}", bt.len(), &bi[..bi.len().min(5)]));
        t.check(if *name == "TIC" { "TIC exact" } else { "BPC exact" }, 0, format!("{}", at == bt && ai == bi), "true".into());
    }

    // Extended arrays and vendor centroiding, compared on full data.
    let ext_n = native.len().min(max).min(300);
    for centroiding in [false, true] {
        native.set_detail_level(mzdata::io::DetailLevel::Full);
        reference.set_detail_level(mzdata::io::DetailLevel::Full);
        native.set_load_extended_spectrum_data(true);
        reference.set_load_extended_spectrum_data(true);
        native.set_centroiding(centroiding);
        reference.set_centroiding(centroiding);
        for i in 0..ext_n {
            let a = native.get_spectrum_by_index(i).expect("native spectrum");
            let b = reference.get_spectrum_by_index(i).expect("reference spectrum");
            let peaks = |s: &mzdata::spectrum::MultiLayerSpectrum| {
                s.peaks.as_ref().map(|p| p.iter().map(|x| (x.mz, x.intensity)).collect::<Vec<_>>())
            };
            let what = if centroiding { "vendor centroids" } else { "peaks" };
            t.check(what, i, format!("{:?}", peaks(&a).map(|v| v.len())), format!("{:?}", peaks(&b).map(|v| v.len())));
            if peaks(&a) != peaks(&b) {
                t.check(if centroiding { "vendor centroid values" } else { "peak values" }, i, "differ".into(), "same".into());
            }
            let arrays = |s: &mzdata::spectrum::MultiLayerSpectrum| -> Vec<String> {
                let Some(m) = s.arrays.as_ref() else { return vec![] };
                let mut v: Vec<String> = m
                    .iter()
                    .map(|(k, a)| {
                        let vals: Vec<f64> = match a.to_f64() {
                            Ok(x) => x.to_vec(),
                            Err(_) => a.to_i32().map(|x| x.iter().map(|v| *v as f64).collect()).unwrap_or_default(),
                        };
                        // m/z values are checked with a tolerance by thermo_native_compare
                        let h = if *k == mzdata::spectrum::ArrayType::MZArray {
                            0
                        } else {
                            vals.iter().fold(0u64, |h, x| h.wrapping_mul(31).wrapping_add(x.to_bits()))
                        };
                        format!("{k:?}:{:?}:n={}:h={h:x}", a.dtype, vals.len())
                    })
                    .collect();
                v.sort();
                v
            };
            let what = if centroiding { "extended arrays (centroiding)" } else { "extended arrays" };
            t.check(what, i, arrays(&a).join(" "), arrays(&b).join(" "));
        }
    }
    native.set_load_extended_spectrum_data(false);
    reference.set_load_extended_spectrum_data(false);
    native.set_centroiding(false);
    reference.set_centroiding(false);
    native.set_detail_level(mzdata::io::DetailLevel::MetadataOnly);
    reference.set_detail_level(mzdata::io::DetailLevel::MetadataOnly);

    let n = native.len().min(max);
    for i in 0..n {
        let a = native.get_spectrum_by_index(i).expect("native spectrum");
        let b = reference.get_spectrum_by_index(i).expect("reference spectrum");
        let (da, db) = (&a.description, &b.description);
        t.check("id", i, da.id.clone(), db.id.clone());
        t.check("ms level", i, da.ms_level.to_string(), db.ms_level.to_string());
        t.check("polarity", i, format!("{:?}", da.polarity), format!("{:?}", db.polarity));
        t.check("continuity", i, format!("{:?}", da.signal_continuity), format!("{:?}", db.signal_continuity));
        let (ea, eb) = (da.acquisition.first_scan().unwrap(), db.acquisition.first_scan().unwrap());
        t.check("start time", i, ea.start_time.to_string(), eb.start_time.to_string());
        t.check("injection time", i, ea.injection_time.to_string(), eb.injection_time.to_string());
        t.check("scan windows", i, format!("{:?}", ea.scan_windows), format!("{:?}", eb.scan_windows));
        t.check("instrument config id", i, ea.instrument_configuration_id.to_string(), eb.instrument_configuration_id.to_string());
        t.check("scan event params", i, params_without(ea.params(), &[]), params_without(eb.params(), &[]));
        t.check("spectrum params", i, params_without(a.params(), &[]), params_without(b.params(), &[]));
        t.check("precursor count", i, da.precursor.len().to_string(), db.precursor.len().to_string());
        for (pa, pb) in da.precursor.iter().zip(db.precursor.iter()) {
            let ion = |p: &mzdata::spectrum::Precursor| {
                let x = p.ion().unwrap();
                format!("mz={} z={:?} I={}", x.mz, x.charge, x.intensity)
            };
            t.check("precursor ion", i, ion(pa), ion(pb));
            t.check("precursor id", i, format!("{:?}", pa.precursor_id), format!("{:?}", pb.precursor_id));
            t.check("isolation window", i, format!("{:?}", pa.isolation_window), format!("{:?}", pb.isolation_window));
            let act = |p: &mzdata::spectrum::Precursor| {
                format!("{:?} E={} [{}]", p.activation.methods(), p.activation.energy, params_without(p.activation.params(), &[]))
            };
            t.check("activation", i, act(pa), act(pb));
        }
    }
    println!("file {path}: compared {n} spectra");
    if t.mismatches.is_empty() {
        println!("all metadata identical");
    }
    for (k, (count, examples)) in &t.mismatches {
        println!("MISMATCH {k}: {count}");
        for e in examples {
            println!("{e}");
        }
    }
    Ok(())
}
