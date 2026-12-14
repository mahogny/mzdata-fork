//! Ion mobility (IM-QTOF, 6560) data: `IMSFrame.bin` and the frame form of
//! `MSScan.bin`.
//!
//! An IM-QTOF run is a sequence of frames. `IMSFrame.bin` holds one record
//! per frame (method, retention time, fragmentation class, ...), laid out
//! as `IMSFrame.xsd` describes, after a header whose size is the `i32` at
//! byte `0x48`. `MSScan.bin` then holds, per frame, a record for the total
//! frame spectrum (drift bin 0) followed by one per non-empty drift bin,
//! laid out as its `MSScan.xsd` describes (no repeated block descriptors:
//! one profile and one peak payload per record). The frame methods of
//! `IMSFrameMeth.xml` give the drift bin width (`FrameDtPeriod`, ms) and
//! the polarity.
//!
//! As in ProteoWizard's output (with Agilent's reader), the drift bin scans
//! are reported (the total frame spectra are not), each with the frame's
//! retention time and drift time $(bin - 1) \cdot$ `FrameDtPeriod`, and
//! numbered $(frame - 1)(M - 1) + bin - 1$ with $M$ the largest
//! `MaxMsPerFrame` of the frame methods (checked on three files, one with
//! a different `MaxMsPerFrame` per method). Frames of fragmentation class
//! 2 (the high energy frames of all-ions acquisitions) are MS2.
use std::collections::HashMap;
use std::io;
use std::path::Path;

use super::scan::{FlatLayout, ScanRecord, SpectrumBlock};
use super::xml;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Whether the scan file is the frame form.
pub(crate) fn is_frame_schema(scan_xsd: &Path) -> bool {
    FlatLayout::new(scan_xsd, "ScanRecordType").is_ok_and(|l| l.has("DriftBin") && l.has("FrameID"))
}

#[derive(Debug, Clone)]
struct FrameMethod {
    dt_period: f64,
    polarity: Option<i64>,
    /// The collision energy when it is fixed (`FragEnergyMode` 1).
    fixed_energy: Option<f64>,
    calibration_id: Option<i64>,
    max_ms_per_frame: i64,
}

#[derive(Debug, Clone)]
struct Frame {
    method: i64,
    time: f64,
    frag_class: i64,
}

fn i32_at(b: &[u8], p: usize) -> io::Result<i32> {
    b.get(p..p + 4).map(|s| i32::from_le_bytes(s.try_into().unwrap())).ok_or_else(|| invalid("file too short"))
}

/// The drift bin scans of an IM-QTOF run, and every record (with the total
/// frame spectra) for checking the payload layout.
pub(crate) fn load(acq_data: &Path, find: impl Fn(&str) -> Option<std::path::PathBuf>) -> io::Result<(Vec<ScanRecord>, Vec<ScanRecord>)> {
    let need = |name: &str| find(name).ok_or_else(|| invalid(format!("AcqData/{name} not found")));

    let methods_root = xml::parse_file(&need("IMSFrameMeth.xml")?)?;
    let mut methods = HashMap::new();
    for m in methods_root.children_named("FrameMethod") {
        let id: i64 = m
            .attr("FrameMethId")
            .and_then(|v| v.trim().parse().ok())
            .ok_or_else(|| invalid("IMSFrameMeth.xml: frame method without id"))?;
        let num = |name: &str| m.child_text(name).and_then(|v| v.trim().parse::<f64>().ok());
        let dt_period = num("FrameDtPeriod").ok_or_else(|| invalid("IMSFrameMeth.xml: no FrameDtPeriod"))?;
        methods.insert(
            id,
            FrameMethod {
                dt_period,
                polarity: num("IonPolarity").map(|v| v as i64),
                fixed_energy: if num("FragEnergyMode") == Some(1.0) { num("FragEnergy") } else { None },
                calibration_id: num("DefMassCalId").map(|v| v as i64),
                max_ms_per_frame: num("MaxMsPerFrame")
                    .ok_or_else(|| invalid("IMSFrameMeth.xml: no MaxMsPerFrame"))? as i64,
            },
        );
    }

    let frame_stride = methods.values().map(|m| m.max_ms_per_frame).max().unwrap_or(1) - 1;
    let frame_bin = std::fs::read(need("IMSFrame.bin")?)?;
    let frame_layout = FlatLayout::new(&need("IMSFrame.xsd")?, "FrameRecordType")?;
    let header = i32_at(&frame_bin, 0x48)? as usize;
    let payload = frame_bin.len().checked_sub(header).ok_or_else(|| invalid("IMSFrame.bin: shorter than its header"))?;
    if frame_layout.size == 0 || payload % frame_layout.size != 0 {
        return Err(invalid(format!("IMSFrame.bin: {payload} bytes are not whole {} byte records", frame_layout.size)));
    }
    let mut frames = HashMap::new();
    for rec in frame_bin[header..].chunks_exact(frame_layout.size) {
        let req = |n: &str| frame_layout.get(rec, n).ok_or_else(|| invalid(format!("IMSFrame.xsd: no field {n}")));
        frames.insert(
            req("FrameId")? as i64,
            Frame {
                method: req("FrameMethodId")? as i64,
                time: req("FrameScanTime")?,
                frag_class: frame_layout.get(rec, "FragClass").map(|v| v as i64).unwrap_or(0),
            },
        );
    }

    let scan_bin = std::fs::read(need("MSScan.bin")?)?;
    let layout = FlatLayout::new(&need("MSScan.xsd")?, "ScanRecordType")?;
    let header = i32_at(&scan_bin, 0x58)? as usize;
    let payload = scan_bin.len().checked_sub(header).ok_or_else(|| invalid("MSScan.bin: shorter than its header"))?;
    if layout.size == 0 || payload % layout.size != 0 {
        return Err(invalid(format!("MSScan.bin: {payload} bytes are not whole {} byte records", layout.size)));
    }
    let mut all = Vec::new();
    let mut drift = Vec::new();
    for rec in scan_bin[header..].chunks_exact(layout.size) {
        let req = |n: &str| layout.get(rec, n).ok_or_else(|| invalid(format!("MSScan.xsd: no field {n}")));
        let frame_id = req("FrameID")? as i64;
        let frame = frames.get(&frame_id).ok_or_else(|| invalid(format!("MSScan.bin: unknown frame {frame_id}")))?;
        let method = methods
            .get(&frame.method)
            .ok_or_else(|| invalid(format!("IMSFrame.bin: unknown frame method {}", frame.method)))?;
        let bin = req("DriftBin")? as i64;
        let mut blocks = Vec::new();
        for (slot, prefix) in [(0usize, "MsProf"), (1, "MsPeak")] {
            let fmt = layout.get(rec, &format!("{prefix}SpecFmtId"));
            let count = layout.get(rec, &format!("{prefix}ByteCount"));
            let offset = layout.get(rec, &format!("{prefix}Offset"));
            let points = layout.get(rec, &format!("{prefix}PointCount"));
            if let (Some(fmt), Some(count), Some(offset), Some(points)) = (fmt, count, offset, points) {
                if count > 0.0 && offset >= 0.0 && points > 0.0 {
                    blocks.push(SpectrumBlock {
                        slot,
                        format_id: fmt as i32,
                        offset: offset as u64,
                        byte_count: count as u64,
                        point_count: points as usize,
                        min_x: None,
                        max_x: None,
                    });
                }
            }
        }
        let fixed = |v: Option<f64>| v.filter(|x| x.is_finite());
        let ms_level = if frame.frag_class == 2 { 2 } else { 1 };
        let r = ScanRecord {
            scan_id: if bin > 0 { (frame_id - 1) * frame_stride + bin - 1 } else { req("ScanID")? as i64 },
            scan_method_id: Some(frame.method),
            time_segment_id: None,
            scan_time: frame.time,
            ms_level,
            scan_type: if ms_level == 2 { 512 } else { 1 },
            tic: fixed(layout.get(rec, "TIC")).unwrap_or(0.0),
            base_peak_mz: fixed(layout.get(rec, "TfsBasePeakMz")).unwrap_or(0.0),
            base_peak_value: fixed(layout.get(rec, "BaseAbund")).unwrap_or(0.0).max(0.0),
            ion_polarity: method.polarity,
            fragmentor: None,
            collision_energy: if ms_level == 2 { method.fixed_energy } else { None },
            mz_of_interest: None,
            measured_mass_range: None,
            calibration_id: method.calibration_id,
            blocks,
            drift_time: (bin > 0).then(|| (bin - 1) as f64 * method.dt_period),
        };
        if bin > 0 {
            drift.push(r.clone());
        }
        all.push(r);
    }
    let _ = acq_data;
    Ok((drift, all))
}
