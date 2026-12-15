//! Validate a native reader against a reference export of the same run
//! (usually ProteoWizard msconvert mzML made with the vendor library).
//!
//! Usage:
//!   reader_validate [options] <native> <reference.mzML>
//!
//! The native file is opened through the format dispatch (`MZReader`), so
//! every reader compiled in can be checked with the same code. Reference
//! spectra are matched to ours by native id (default) or by index.
//!
//! Checked per spectrum: MS level, polarity, scan start time, signal
//! continuity, the precursor (selected ion m/z and charge, isolation window,
//! activation method and energy), the scan ion mobility, and the peaks
//! (m/z in ppm, intensity relative to the reference). Chromatograms are
//! matched by id and their times and intensities compared.
//!
//! Options:
//!   --match id|index    how to pair spectra (default id)
//!   --mz-ppm X          m/z tolerance in ppm (default 1)
//!   --int-rel X         relative intensity tolerance (default 1e-3)
//!   --rt-tol X          start time tolerance in minutes (default 1e-3)
//!   --im-tol X          ion mobility tolerance (default 1e-4)
//!   --ce-tol X          collision energy tolerance (default 1e-3)
//!   --no-chrom          skip chromatograms
//!   --sparse-srm       ignore zero-only differences in SRM traces
//!   --omit-chrom ID     omit this named reference chromatogram
//!   --ms-only           compare mass spectra and MS chromatograms
//!   --sort-points       align points by m/z, mobility, then intensity
//!   --no-scan-mobility  compare point mobility only
//!   --chrom-sample N    compare TIC and BPC against SCIEX sample N
//!   --no-peaks          skip peak comparison
//!   --nonzero-peaks     compare points with nonzero intensities
//!   --show N            print the first N problem spectra (default 10)
//!   --tsv PATH          write one row of metrics per reference spectrum
//!   --skip a,b          known gaps: report these checks but do not fail on
//!                       them (ms_level, polarity, rt, continuity,
//!                       precursor_mz, charge, isolation, activation,
//!                       mobility, peaks, chrom)
//!
//! Prints one summary line starting with `RESULT` (key=value fields) and
//! exits with status 1 when any check fails.
use std::io::Write;

use mzdata::io::{MZReader, MzMLReader};
use mzdata::prelude::*;
use mzdata::spectrum::{IsolationWindowState, MultiLayerSpectrum, ScanPolarity};

struct Opts {
    by_index: bool,
    mz_ppm: f64,
    int_rel: f64,
    rt_tol: f64,
    im_tol: f64,
    ce_tol: f64,
    chrom: bool,
    omit_chrom: Vec<String>,
    sparse_srm: bool,
    ms_only: bool,
    sort_points: bool,
    scan_mobility: bool,
    chrom_sample: Option<usize>,
    peaks: bool,
    nonzero_peaks: bool,
    show: usize,
    tsv: Option<String>,
    skip: Vec<String>,
}

fn parse() -> (String, String, Opts) {
    let mut o = Opts {
        by_index: false,
        mz_ppm: 1.0,
        int_rel: 1e-3,
        rt_tol: 1e-3,
        im_tol: 1e-4,
        ce_tol: 1e-3,
        chrom: true,
        omit_chrom: Vec::new(),
        sparse_srm: false,
        ms_only: false,
        sort_points: false,
        scan_mobility: true,
        chrom_sample: None,
        peaks: true,
        nonzero_peaks: false,
        show: 10,
        tsv: None,
        skip: Vec::new(),
    };
    let mut pos = Vec::new();
    let mut args = std::env::args().skip(1);
    let num = |a: Option<String>, name: &str| -> f64 {
        a.and_then(|v| v.parse().ok()).unwrap_or_else(|| panic!("{name} needs a number"))
    };
    while let Some(a) = args.next() {
        match a.as_str() {
            "--match" => o.by_index = args.next().as_deref() == Some("index"),
            "--mz-ppm" => o.mz_ppm = num(args.next(), &a),
            "--int-rel" => o.int_rel = num(args.next(), &a),
            "--rt-tol" => o.rt_tol = num(args.next(), &a),
            "--im-tol" => o.im_tol = num(args.next(), &a),
            "--ce-tol" => o.ce_tol = num(args.next(), &a),
            "--no-chrom" => o.chrom = false,
            "--sparse-srm" => o.sparse_srm = true,
            "--omit-chrom" => o.omit_chrom.push(args.next().expect("--omit-chrom requires an ID")),
            "--ms-only" => o.ms_only = true,
            "--sort-points" => o.sort_points = true,
            "--no-scan-mobility" => o.scan_mobility = false,
            "--chrom-sample" => {
                o.chrom_sample = Some(args.next().and_then(|v| v.parse().ok())
                    .filter(|&n| n > 0).expect("--chrom-sample requires a positive integer"));
            }
            "--no-peaks" => o.peaks = false,
            "--nonzero-peaks" => o.nonzero_peaks = true,
            "--show" => o.show = num(args.next(), &a) as usize,
            "--tsv" => o.tsv = args.next(),
            "--skip" => o.skip.extend(args.next().unwrap_or_default().split(',').map(|v| v.trim().to_string())),
            _ => pos.push(a),
        }
    }
    if pos.len() != 2 {
        eprintln!("usage: reader_validate [options] <native> <reference.mzML>");
        std::process::exit(2);
    }
    let r = pos.pop().unwrap();
    let n = pos.pop().unwrap();
    (n, r, o)
}

fn points(s: &MultiLayerSpectrum) -> (Vec<f64>, Vec<f32>) {
    if let Some(p) = &s.peaks {
        (p.iter().map(|p| p.mz).collect(), p.iter().map(|p| p.intensity).collect())
    } else if let Some(a) = &s.arrays {
        (
            a.mzs().map(|v| v.to_vec()).unwrap_or_default(),
            a.intensities().map(|v| v.to_vec()).unwrap_or_default(),
        )
    } else {
        Default::default()
    }
}

fn point_order(spectrum: &MultiLayerSpectrum, points: &(Vec<f64>, Vec<f32>)) -> Vec<usize> {
    let (mz, intensity) = points;
    let mobility = spectrum.raw_arrays().and_then(|arrays| arrays.ion_mobility().ok())
        .filter(|(values, _)| values.len() == mz.len());
    let mobility_at = |i: usize| mobility.as_ref().map_or(0.0, |(values, _)| values[i]);
    let mut order: Vec<_> = (0..mz.len()).collect();
    order.sort_by(|&a, &b| {
        // Ignore calculator rounding when placing points with repeated m/z.
        // Tolerances are applied to the original values after alignment.
        (mz[a] * 1e8).round().total_cmp(&(mz[b] * 1e8).round())
            .then_with(|| mobility_at(a).total_cmp(&mobility_at(b)))
            .then_with(|| intensity[a].total_cmp(&intensity[b]))
    });
    order
}


fn ppm(a: f64, b: f64) -> f64 {
    if b == 0.0 {
        (a - b).abs() * 1e6
    } else {
        ((a - b) / b).abs() * 1e6
    }
}

fn rel(a: f64, b: f64) -> f64 {
    let d = (a - b).abs();
    if b.abs() > 0.0 {
        d / b.abs()
    } else {
        d
    }
}

/// Peak agreement between our points and the reference's.
#[derive(Default, Clone, Copy)]
struct PeakCmp {
    n_ref: usize,
    n_ours: usize,
    /// reference points with one of ours within tolerance
    matched: usize,
    /// matched points whose intensity agrees within tolerance
    same_intensity: usize,
    worst_ppm: f64,
    worst_int: f64,
}

fn compare_peaks(ours: &(Vec<f64>, Vec<f32>), reference: &(Vec<f64>, Vec<f32>), o: &Opts) -> PeakCmp {
    let (omz, oint) = ours;
    let (rmz, rint) = reference;
    let mut c = PeakCmp { n_ref: rmz.len(), n_ours: omz.len(), ..Default::default() };
    // pairwise when the lengths agree; this also handles repeated m/z values
    let pairs: Vec<(usize, usize)> = if omz.len() == rmz.len() {
        (0..rmz.len()).filter(|&i| ppm(omz[i], rmz[i]) <= o.mz_ppm).map(|i| (i, i)).collect()
    } else {
        // greedy nearest neighbour on sorted m/z, each of ours used once
        let mut order: Vec<usize> = (0..omz.len()).collect();
        order.sort_by(|a, b| omz[*a].total_cmp(&omz[*b]));
        let sorted: Vec<f64> = order.iter().map(|i| omz[*i]).collect();
        let mut used = vec![false; sorted.len()];
        let mut out = Vec::new();
        for (ri, &m) in rmz.iter().enumerate() {
            let at = sorted.partition_point(|v| *v < m);
            let mut best: Option<(usize, f64)> = None;
            for k in [at.wrapping_sub(1), at, at + 1] {
                if k < sorted.len() && !used[k] {
                    let d = ppm(sorted[k], m);
                    if d <= o.mz_ppm && best.map_or(true, |(_, bd)| d < bd) {
                        best = Some((k, d));
                    }
                }
            }
            if let Some((k, _)) = best {
                used[k] = true;
                out.push((order[k], ri));
            }
        }
        out
    };
    c.matched = pairs.len();
    for (oi, ri) in pairs {
        let d = ppm(omz[oi], rmz[ri]);
        c.worst_ppm = c.worst_ppm.max(d);
        let r = rel(oint[oi] as f64, rint[ri] as f64);
        c.worst_int = c.worst_int.max(r);
        if r <= o.int_rel {
            c.same_intensity += 1;
        }
    }
    // unmatched pairs in the same-length case still say something about m/z
    if omz.len() == rmz.len() {
        for i in 0..rmz.len() {
            c.worst_ppm = c.worst_ppm.max(ppm(omz[i], rmz[i]));
        }
    }
    c
}

#[derive(Default)]
struct Tally {
    checked: usize,
    failed: usize,
}

impl Tally {
    fn add(&mut self, ok: bool) -> bool {
        self.checked += 1;
        if !ok {
            self.failed += 1;
        }
        ok
    }
}

#[derive(Default)]
struct Totals {
    reference: usize,
    missing: usize,
    ms_level: Tally,
    polarity: Tally,
    rt: Tally,
    continuity: Tally,
    precursor_mz: Tally,
    charge: Tally,
    isolation: Tally,
    activation: Tally,
    mobility: Tally,
    peak_count: Tally,
    peaks_spectra: Tally,
    points_ref: usize,
    points_matched: usize,
    points_same_int: usize,
    worst_ppm: f64,
    worst_int: f64,
    worst_rt: f64,
    chrom: Tally,
    chrom_missing: usize,
}

fn fmt_tally(name: &str, t: &Tally) -> String {
    format!("{name}={}/{}", t.checked - t.failed, t.checked)
}

fn main() -> std::io::Result<()> {
    let (native, reference_path, o) = parse();
    let mut ours = MZReader::open_path(&native)?;
    let mut reference = MzMLReader::open_path(&reference_path)?;
    let mut tsv = match &o.tsv {
        Some(p) => {
            let mut f = std::io::BufWriter::new(std::fs::File::create(p)?);
            writeln!(
                f,
                "id\tindex\tms_level_ref\tms_level\trt_ref\trt\tn_ref\tn_ours\tmatched\tsame_int\tworst_ppm\tworst_int\tissues"
            )?;
            Some(f)
        }
        None => None,
    };

    let mut t = Totals::default();
    let mut shown = 0usize;
    for r in reference.by_ref() {
        if o.ms_only && r.ms_level() == 0 {
            continue;
        }
        t.reference += 1;
        let found = if o.by_index { ours.get_spectrum_by_index(r.index()) } else { ours.get_spectrum_by_id(r.id()) };
        let Some(s) = found else {
            t.missing += 1;
            if shown < o.show {
                shown += 1;
                println!("{}: missing", r.id());
            }
            continue;
        };
        let mut issues: Vec<String> = Vec::new();

        if !t.ms_level.add(s.ms_level() == r.ms_level()) {
            issues.push(format!("ms level {} vs {}", s.ms_level(), r.ms_level()));
        }
        if r.polarity() != ScanPolarity::Unknown && !t.polarity.add(s.polarity() == r.polarity()) {
            issues.push(format!("polarity {:?} vs {:?}", s.polarity(), r.polarity()));
        }
        let drt = (s.start_time() - r.start_time()).abs();
        t.worst_rt = t.worst_rt.max(drt);
        if !t.rt.add(drt <= o.rt_tol) {
            issues.push(format!("rt {:.6} vs {:.6}", s.start_time(), r.start_time()));
        }
        if !t.continuity.add(s.signal_continuity() == r.signal_continuity()) {
            issues.push(format!("continuity {:?} vs {:?}", s.signal_continuity(), r.signal_continuity()));
        }

        match (s.precursor(), r.precursor()) {
            (None, None) => {}
            (Some(_), None) => issues.push("precursor present, reference has none".into()),
            (None, Some(_)) => {
                t.precursor_mz.add(false);
                issues.push("precursor missing".into());
            }
            (Some(sp), Some(rp)) => {
                if let Some(ri) = rp.ions.first() {
                    match sp.ions.first() {
                        Some(si) => {
                            if !t.precursor_mz.add(ppm(si.mz, ri.mz) <= o.mz_ppm) {
                                issues.push(format!("precursor m/z {} vs {}", si.mz, ri.mz));
                            }
                            if ri.charge.is_some() && !t.charge.add(si.charge == ri.charge) {
                                issues.push(format!("charge {:?} vs {:?}", si.charge, ri.charge));
                            }
                        }
                        None => {
                            t.precursor_mz.add(false);
                            issues.push("selected ion missing".into());
                        }
                    }
                }
                let (sw, rw) = (&sp.isolation_window, &rp.isolation_window);
                let explicit_none = matches!(rw.flags, IsolationWindowState::NoIsolation);
                let target = rw.target.is_finite() && rw.target != 0.0;
                // mzML uses zero for a bound omitted from a target-only reference.
                let lower = rw.lower_bound.is_finite() && rw.lower_bound != 0.0;
                let upper = rw.upper_bound.is_finite() && rw.upper_bound != 0.0;
                if target || lower || upper || explicit_none {
                    let close = |a: f32, b: f32| (a.is_nan() && b.is_nan()) || (a - b).abs() <= 1e-3 * b.abs().max(1.0);
                    let ok = (!target || close(sw.target, rw.target))
                        && (!lower || close(sw.lower_bound, rw.lower_bound))
                        && (!upper || close(sw.upper_bound, rw.upper_bound))
                        && (!explicit_none || matches!(sw.flags, IsolationWindowState::NoIsolation));
                    if !t.isolation.add(ok) {
                        issues.push(format!(
                            "isolation {}/{}/{} vs {}/{}/{}",
                            sw.lower_bound, sw.target, sw.upper_bound, rw.lower_bound, rw.target, rw.upper_bound
                        ));
                    }
                }
                let (sa, ra) = (&sp.activation, &rp.activation);
                if ra.method().is_some() || ra.energy != 0.0 {
                    let ok = sa.method() == ra.method() && ((sa.energy - ra.energy).abs() as f64) <= o.ce_tol;
                    if !t.activation.add(ok) {
                        issues.push(format!(
                            "activation {:?} {} vs {:?} {}",
                            sa.method(),
                            sa.energy,
                            ra.method(),
                            ra.energy
                        ));
                    }
                }
            }
        }

        let mut ours_points = if o.peaks || o.sort_points { points(&s) } else { Default::default() };
        let mut reference_points = if o.peaks || o.sort_points { points(&r) } else { Default::default() };
        let alignment = o.sort_points.then(|| {
            let ours = point_order(&s, &ours_points);
            let reference = point_order(&r, &reference_points);
            for (p, order) in [(&mut ours_points, &ours), (&mut reference_points, &reference)] {
                *p = order.iter().map(|&i| (p.0[i], p.1[i])).unzip();
            }
            (ours, reference)
        });
        if let Some(rim) = r.ion_mobility().filter(|_| o.scan_mobility) {
            let ok = s.ion_mobility().map_or(false, |v| (v - rim).abs() <= o.im_tol);
            if !t.mobility.add(ok) {
                issues.push(format!("ion mobility {:?} vs {rim}", s.ion_mobility()));
            }
        }

        if let Some((reference_mobility, reference_kind)) = r.raw_arrays().and_then(|a| a.ion_mobility().ok()) {
            let actual_mobility = s.raw_arrays().and_then(|a| a.ion_mobility().ok());
            let ok = actual_mobility.as_ref().is_some_and(|(values, kind)| {
                let close = |a: f64, b: f64| (a.is_nan() && b.is_nan()) || (a - b).abs() <= o.im_tol;
                *kind == reference_kind && values.len() == reference_mobility.len()
                    && if let Some((ours, reference)) = &alignment {
                        ours.len() == values.len() && reference.len() == reference_mobility.len()
                            && ours.iter().zip(reference).all(|(&a, &b)| close(values[a], reference_mobility[b]))
                    } else {
                        values.iter().zip(reference_mobility.iter()).all(|(&a, &b)| close(a, b))
                    }
            });
            if !t.mobility.add(ok) {
                issues.push(format!("point ion mobility {:?} vs {} points ({reference_kind:?})",
                    actual_mobility.as_ref().map(|(values, kind)| (values.len(), kind)), reference_mobility.len()));
            }
        }

        let mut pc = PeakCmp::default();
        if o.peaks {
            if o.nonzero_peaks {
                for (mz, intensity) in [&mut ours_points, &mut reference_points] {
                    let points = mz.iter().copied().zip(intensity.iter().copied());
                    (*mz, *intensity) = points.filter(|(_, y)| *y != 0.0).unzip();
                }
            }
            pc = compare_peaks(&ours_points, &reference_points, &o);
            t.points_ref += pc.n_ref;
            t.points_matched += pc.matched;
            t.points_same_int += pc.same_intensity;
            t.worst_ppm = t.worst_ppm.max(pc.worst_ppm);
            t.worst_int = t.worst_int.max(pc.worst_int);
            if !t.peak_count.add(pc.n_ref == pc.n_ours) {
                issues.push(format!("points {} vs {}", pc.n_ours, pc.n_ref));
            }
            let ok = pc.matched == pc.n_ref && pc.same_intensity == pc.n_ref;
            if !t.peaks_spectra.add(ok) {
                issues.push(format!(
                    "peaks matched {}/{}, same intensity {}, worst {:.3} ppm, worst intensity {:.2e}",
                    pc.matched, pc.n_ref, pc.same_intensity, pc.worst_ppm, pc.worst_int
                ));
            }
        }

        if !issues.is_empty() && shown < o.show {
            shown += 1;
            println!("{}: {}", r.id(), issues.join("; "));
        }
        if let Some(f) = tsv.as_mut() {
            writeln!(
                f,
                "{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{:.4}\t{:.3e}\t{}",
                r.id(),
                r.index(),
                r.ms_level(),
                s.ms_level(),
                r.start_time(),
                s.start_time(),
                pc.n_ref,
                pc.n_ours,
                pc.matched,
                pc.same_intensity,
                pc.worst_ppm,
                pc.worst_int,
                issues.join("; ")
            )?;
        }
    }

    if t.reference == 0 && (!o.chrom || reference.count_chromatograms() == 0) {
        return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "no reference spectra or chromatograms to compare"));
    }

    if o.chrom {
        let n = reference.count_chromatograms();
        for i in 0..n {
            let rc = reference.get_chromatogram_by_index(i).ok_or_else(|| {
                std::io::Error::new(std::io::ErrorKind::InvalidData, format!("failed to read reference chromatogram {i}"))
            })?;
            if o.omit_chrom.iter().any(|id| id == rc.id())
                || (o.ms_only && rc.description().chromatogram_type.is_electromagnetic_radiation())
            {
                continue;
            }
            let sample_id;
            let id = match o.chrom_sample {
                Some(sample) if matches!(rc.id(), "TIC" | "BPC") => {
                    sample_id = format!("{} sample={sample}", rc.id());
                    sample_id.as_str()
                }
                _ => rc.id(),
            };
            let Some(sc) = ours.get_chromatogram_by_id(id) else {
                t.chrom_missing += 1;
                if shown < o.show {
                    shown += 1;
                    println!("chromatogram {}: missing", rc.id());
                }
                continue;
            };
            let sparse = o.sparse_srm && matches!(rc.description().chromatogram_type,
                mzdata::spectrum::ChromatogramType::SelectedReactionMonitoringChromatogram);
            let reference_trace = (rc.time().unwrap_or_default(), rc.intensity().unwrap_or_default());
            let actual_trace = (sc.time().unwrap_or_default(), sc.intensity().unwrap_or_default());
            let (mut rt, mut ri) = (&reference_trace.0[..], &reference_trace.1[..]);
            let (mut st, mut si) = (&actual_trace.0[..], &actual_trace.1[..]);
            let sparse_trace = |t: &[f64], i: &[f32]| -> (Vec<f64>, Vec<f32>) {
                t.iter().copied().zip(i.iter().copied()).filter(|(_, value)| *value != 0.0).unzip()
            };
            let (sparse_reference, sparse_actual);
            if sparse && rt.len() == ri.len() && st.len() == si.len() {
                sparse_reference = sparse_trace(rt, ri);
                sparse_actual = sparse_trace(st, si);
                (rt, ri) = (&sparse_reference.0, &sparse_reference.1);
                (st, si) = (&sparse_actual.0, &sparse_actual.1);
            }
            let ok = rt.len() == st.len() && ri.len() == si.len() && rt.len() == ri.len()
                && rt.iter().zip(st.iter()).all(|(a, b)| (a - b).abs() <= o.rt_tol)
                && ri.iter().zip(si.iter()).all(|(a, b)| rel(*b as f64, *a as f64) <= o.int_rel);
            if !t.chrom.add(ok) && shown < o.show {
                shown += 1;
                let first = (0..rt.len().min(st.len()))
                    .find(|i| (rt[*i] - st[*i]).abs() > o.rt_tol || rel(si[*i] as f64, ri[*i] as f64) > o.int_rel);
                let detail = match first {
                    Some(i) => format!("first difference at {i}: ({}, {}) vs ({}, {})", st[i], si[i], rt[i], ri[i]),
                    None => "lengths differ".to_string(),
                };
                println!("chromatogram {}: {} points vs {}; {detail}", rc.id(), st.len(), rt.len());
            }
        }
    }

    if t.reference == 0 && t.chrom.checked == 0 && t.chrom_missing == 0 {
        return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "no reference spectra or chromatograms matched the filters"));
    }

    let checks: [(&str, &Tally); 11] = [
        ("ms_level", &t.ms_level),
        ("polarity", &t.polarity),
        ("rt", &t.rt),
        ("continuity", &t.continuity),
        ("precursor_mz", &t.precursor_mz),
        ("charge", &t.charge),
        ("isolation", &t.isolation),
        ("activation", &t.activation),
        ("mobility", &t.mobility),
        ("peaks", &t.peaks_spectra),
        ("chrom", &t.chrom),
    ];
    let failed = t.missing
        + if o.skip.iter().any(|v| v == "chrom") { 0 } else { t.chrom_missing }
        + checks.iter().filter(|(n, _)| !o.skip.iter().any(|v| v == n)).map(|(_, x)| x.failed).sum::<usize>();
    println!(
        "RESULT status={} native={} reference={} spectra={} missing={} {} {} {} {} {} {} {} {} {} {} {} points_matched={}/{} points_same_intensity={}/{} worst_ppm={:.4} worst_int_rel={:.3e} worst_rt={:.2e} {} chrom_missing={} skipped={}",
        if failed == 0 { "PASS" } else { "FAIL" },
        native,
        reference_path,
        t.reference,
        t.missing,
        fmt_tally("ms_level", &t.ms_level),
        fmt_tally("polarity", &t.polarity),
        fmt_tally("rt", &t.rt),
        fmt_tally("continuity", &t.continuity),
        fmt_tally("precursor_mz", &t.precursor_mz),
        fmt_tally("charge", &t.charge),
        fmt_tally("isolation", &t.isolation),
        fmt_tally("activation", &t.activation),
        fmt_tally("mobility", &t.mobility),
        fmt_tally("peak_count", &t.peak_count),
        fmt_tally("peaks", &t.peaks_spectra),
        t.points_matched,
        t.points_ref,
        t.points_same_int,
        t.points_ref,
        t.worst_ppm,
        t.worst_int,
        t.worst_rt,
        fmt_tally("chrom", &t.chrom),
        t.chrom_missing,
        if o.skip.is_empty() { "-".to_string() } else { o.skip.join(",") },
    );
    if failed > 0 {
        std::process::exit(1);
    }
    Ok(())
}
