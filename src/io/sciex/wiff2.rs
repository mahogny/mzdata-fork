//! SQLite index and TOF scan framing used by SCIEX OS.
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

use aes::cipher::{BlockEncrypt, KeyInit};
use aes::Aes128;
use flate2::read::GzDecoder;
use rusqlite::{Connection, OpenFlags};
use serde_json::Value;

use crate::meta::DissociationMethodTerm;

use super::mrm::Transition;
use super::wiff::{
    invalid, Experiment, ExperimentKind, IdxRecord, MethodParameter, TofCalibration, WiffSample,
};

const SQLITE_HEADER: &[u8; 16] = b"SQLite format 3\0";
const RESERVED: usize = 12;
const SAMPLE_HEADER: u64 = 24;
pub(super) const SCAN_HEADER: u64 = 20 + SAMPLE_HEADER;
const TOF_MARKER: [u8; 4] = [0xff; 4];

// The format uses the same SQLite page key across acquisitions.
const PAGE_KEY: [u8; 16] = [
    0x46, 0x39, 0x30, 0x43, 0x41, 0x33, 0x42, 0x34, 0x2d, 0x43, 0x43, 0x37, 0x42, 0x2d, 0x34, 0x34,
];

#[derive(Debug, Clone, Copy)]
pub(super) struct ScanInfo {
    pub cycle: usize,
    pub experiment: usize,
    pub calibration: TofCalibration,
    pub precursor: f64,
    pub charge: i32,
    pub ce: f32,
}

#[derive(Debug, Clone)]
pub(super) struct SampleInfo {
    pub name: Option<String>,
    pub scans: Vec<ScanInfo>,
    pub windows: Vec<Option<(f64, f64)>>,
    pub activation: Vec<DissociationMethodTerm>,
    pub selected_ions: Vec<Option<f64>>,
    pub transitions: Vec<Vec<Transition>>,
}

pub(super) fn has_extension(path: &Path) -> bool {
    path.extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("wiff2"))
}

/// Whether the path has a WIFF2 SQLite header and a companion scan file.
pub fn is_wiff2(path: &Path) -> bool {
    has_extension(path)
        && super::wiff::scan_path_for(path).is_some()
        && File::open(path).is_ok_and(|mut file| {
            let mut header = [0; 24];
            file.read_exact(&mut header).is_ok() && page_size(&header).is_ok()
        })
}

fn page_size(header: &[u8; 24]) -> io::Result<usize> {
    let size = match u16::from_be_bytes([header[16], header[17]]) {
        1 => 65536,
        size => usize::from(size),
    };
    if (512..=65536).contains(&size)
        && size.is_power_of_two()
        && header[20] == RESERVED as u8
        && header[21..24] == [64, 32, 32]
    {
        Ok(size)
    } else {
        Err(invalid("unexpected WIFF2 SQLite page header"))
    }
}

fn decode_index(file: File, out: &mut impl Write) -> io::Result<()> {
    let len = file.metadata()?.len();
    let mut input = BufReader::new(file);
    let mut header = [0; 24];
    input.read_exact(&mut header)?;
    let size = page_size(&header)?;
    if len % size as u64 != 0 {
        return Err(invalid("WIFF2 SQLite index has a partial page"));
    }
    let count = u32::try_from(len / size as u64).map_err(invalid)?;
    let cipher = Aes128::new(&PAGE_KEY.into());
    let mut page = vec![0; size];
    let usable = size - RESERVED;
    for number in 1..=count {
        if number == 1 {
            page[..header.len()].copy_from_slice(&header);
            input.read_exact(&mut page[header.len()..])?;
        } else {
            input.read_exact(&mut page)?;
        }
        let (payload, nonce) = page.split_at_mut(usable);
        let mut state = aes::cipher::Block::<Aes128>::default();
        state[..4].copy_from_slice(&number.to_le_bytes());
        state[4..].copy_from_slice(nonce);
        for block in payload.chunks_mut(16) {
            cipher.encrypt_block(&mut state);
            for (byte, mask) in block.iter_mut().zip(state.iter()) {
                *byte ^= mask;
            }
        }
        if number == 1 {
            if &payload[..16] != SQLITE_HEADER {
                return Err(invalid(
                    "unexpected WIFF2 SQLite signature after page decoding",
                ));
            }
            payload[16..24].copy_from_slice(&header[16..24]);
        }
        nonce.fill(0);
        out.write_all(&page)?;
    }
    Ok(())
}

pub(super) fn read_samples(path: &Path, scan_len: u64) -> io::Result<Vec<WiffSample>> {
    let mut index = tempfile::NamedTempFile::new()?;
    {
        let mut out = BufWriter::new(index.as_file_mut());
        decode_index(File::open(path)?, &mut out)?;
        out.flush()?;
    }
    let db = Connection::open_with_flags(index.path(), OpenFlags::SQLITE_OPEN_READ_ONLY)
        .map_err(invalid)?;
    let mut samples = db
        .prepare("SELECT sample_id, sample_index, deviceRunInfo_id, sample_scan_offset, name FROM sample ORDER BY sample_index")
        .map_err(invalid)?;
    let mut rows = samples.query([]).map_err(invalid)?;
    let mut result = Vec::new();
    while let Some(row) = rows.next().map_err(invalid)? {
        let id: i64 = row.get(0).map_err(invalid)?;
        let number = one_based(row.get(1).map_err(invalid)?)?;
        let device: i64 = row.get(2).map_err(invalid)?;
        let offset: u64 = row.get(3).map_err(invalid)?;
        let base = offset
            .checked_add(SAMPLE_HEADER)
            .ok_or_else(|| invalid("invalid WIFF2 sample offset"))?;
        let mut sample = read_sample(&db, id, number, device, base, scan_len)?;
        sample.wiff2.as_mut().unwrap().name = row.get(4).map_err(invalid)?;
        result.push(sample);
    }
    if result.is_empty() {
        return Err(invalid("WIFF2 index has no samples"));
    }
    Ok(result)
}

fn one_based(index: usize) -> io::Result<usize> {
    index
        .checked_add(1)
        .ok_or_else(|| invalid("WIFF2 index overflow"))
}

fn read_sample(
    db: &Connection,
    id: i64,
    number: usize,
    device: i64,
    base: u64,
    scan_len: u64,
) -> io::Result<WiffSample> {
    let mut experiments = Vec::new();
    let mut windows = Vec::new();
    let mut activation = Vec::new();
    let mut selected_ions = Vec::new();
    let mut cycle_starts = Vec::new();
    let mut transitions = Vec::new();
    let mut query = db.prepare(
        "SELECT e.experiment_id, e.name, e.polarity, e.timeBinsToSum,
                m.startMass, m.stopMass, m.swathStartMass, m.swathEndMass, e.expGroupName, e.experimentRun_info, m.q1Mass, e.experimentRunInfo_id, e.start_cycle
         FROM experimentRunInfo e
         LEFT JOIN massRange m ON m.massRange_id = (
             SELECT min(r.massRange_id) FROM massRange r WHERE r.experimentRunInfo_id = e.experimentRunInfo_id)
         WHERE e.deviceRunInfo_id = ?1 ORDER BY e.experiment_id",
    ).map_err(invalid)?;
    let mut rows = query.query([device]).map_err(invalid)?;
    while let Some(row) = rows.next().map_err(invalid)? {
        let experiment: usize = row.get(0).map_err(invalid)?;
        if experiment != experiments.len() {
            return Err(invalid("WIFF2 experiment indices are not contiguous"));
        }
        let kind = match row.get_ref(1).map_err(invalid)?.as_str().map_err(invalid)? {
            "TOFMS" => ExperimentKind::TofMs,
            "TOFMSMS" => ExperimentKind::TofProductIon,
            "ProductIon" => ExperimentKind::QuadrupoleProductIon,
            "Q1MI" => ExperimentKind::SelectedIonMonitoring,
            "MRM" => ExperimentKind::MultipleReactionMonitoring,
            _ => ExperimentKind::Other(0),
        };
        let polarity: i32 = row.get(2).map_err(invalid)?;
        let start = match polarity {
            1 => Some(1.0),
            -1 | 2 => Some(-1.0),
            _ => None,
        };
        let ion_source = start
            .into_iter()
            .map(|start| MethodParameter {
                name: "IS".into(),
                start,
                stop: start,
            })
            .collect();
        experiments.push(Experiment {
            kind,
            step: row.get(3).map_err(invalid)?,
            scan_low: optional_number(row, 4)?,
            scan_high: optional_number(row, 5)?,
            ion_source,
            parameters: Vec::new(),
            isolation_code: u16::MAX,
        });
        let low = optional_number(row, 6)?;
        let high = optional_number(row, 7)?;
        let group: Option<String> = row.get(8).map_err(invalid)?;
        windows.push(
            (matches!(group.as_deref(), Some("SWATH" | "sMRMhr")) && 0.0 < low && low < high)
                .then_some((low, high)),
        );
        // The vendor uses experiment-local cycle IDs for scheduled MRM-HR.
        cycle_starts.push(if group.as_deref() == Some("sMRMhr") {
            row.get::<_, Option<usize>>(12)
                .map_err(invalid)?
                .unwrap_or_default()
        } else {
            0
        });
        let parameters: Option<Vec<u8>> = row.get(9).map_err(invalid)?;
        activation.push(activation_method(parameters.as_deref())?);
        let q1 = optional_number(row, 10)?;
        selected_ions
            .push((kind == ExperimentKind::SelectedIonMonitoring && q1 > 0.0).then_some(q1));
        transitions.push(if kind == ExperimentKind::MultipleReactionMonitoring {
            read_transitions(db, row.get(11).map_err(invalid)?)?
        } else {
            Vec::new()
        });
    }
    if !experiments.iter().any(|e| {
        e.kind.ms_level().is_some()
            || matches!(
                e.kind,
                ExperimentKind::SelectedIonMonitoring | ExperimentKind::MultipleReactionMonitoring
            )
    }) {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "WIFF2 sample has no supported experiments",
        ));
    }

    let mut records = Vec::new();
    let mut scans = Vec::new();
    let mut query = db
        .prepare(
            "SELECT cycleIndex, experiment_index, offset, size, retentionTime, tic, bpc,
                slope, delay, tdcResolution, precursorMass, precursorCharge, ce
         FROM scanItems WHERE sample_id = ?1 ORDER BY scanIndex",
        )
        .map_err(invalid)?;
    let mut rows = query.query([id]).map_err(invalid)?;
    while let Some(row) = rows.next().map_err(invalid)? {
        let experiment = one_based(row.get(1).map_err(invalid)?)?;
        if experiment > experiments.len() {
            return Err(invalid("WIFF2 scan refers to an unknown experiment"));
        }
        let offset: u64 = row.get(2).map_err(invalid)?;
        let size: u32 = row.get(3).map_err(invalid)?;
        let absolute = base
            .checked_add(offset)
            .ok_or_else(|| invalid("invalid WIFF2 block offset"))?;
        if size > 0
            && absolute
                .checked_add(u64::from(size))
                .is_none_or(|end| end > scan_len)
        {
            return Err(invalid(
                "WIFF2 block extends beyond the companion scan file",
            ));
        }
        records.push(IdxRecord {
            offset: absolute
                .checked_sub(SCAN_HEADER)
                .ok_or_else(|| invalid("invalid WIFF2 sample data offset"))?,
            size,
            time_ms: optional_number(row, 4)? * 60000.0,
            tic: optional_number(row, 5)?,
            base_peak_intensity: optional_number(row, 6)?,
        });
        scans.push(ScanInfo {
            cycle: one_based(
                row.get::<_, usize>(0)
                    .map_err(invalid)?
                    .checked_sub(cycle_starts[experiment - 1])
                    .ok_or_else(|| invalid("WIFF2 scan precedes its experiment's first cycle"))?,
            )?,
            experiment,
            calibration: TofCalibration {
                a: optional_number(row, 7)?,
                b: optional_number(row, 8)?,
                tdc_bin: optional_number(row, 9)?,
            },
            precursor: optional_number(row, 10)?,
            charge: row
                .get::<_, Option<i32>>(11)
                .map_err(invalid)?
                .unwrap_or_default(),
            ce: optional_number(row, 12)? as f32,
        });
    }
    Ok(WiffSample::from_wiff2(
        number,
        records,
        experiments,
        SampleInfo {
            name: None,
            scans,
            windows,
            activation,
            selected_ions,
            transitions,
        },
    ))
}

fn read_transitions(db: &Connection, experiment: i64) -> io::Result<Vec<Transition>> {
    let mut query = db
        .prepare(
            "SELECT m.q1Mass, m.q3Mass, m.compoundId,
                (SELECT p.startValue FROM massRangeParameter p
                 WHERE p.experimentRunInfoId = m.experimentRunInfo_id
                 AND p.massRangeId = m.massRange_id AND p.name = 'CE')
         FROM massRange m WHERE m.experimentRunInfo_id = ?1 ORDER BY m.massRange_id",
        )
        .map_err(invalid)?;
    let mut rows = query.query([experiment]).map_err(invalid)?;
    let mut transitions = Vec::new();
    while let Some(row) = rows.next().map_err(invalid)? {
        let q1 = optional_number(row, 0)? as f32;
        let q3 = optional_number(row, 1)? as f32;
        if !(q1.is_finite() && q1 > 0.0 && q3.is_finite() && q3 > 0.0) {
            return Err(invalid("invalid WIFF2 MRM transition masses"));
        }
        transitions.push(Transition {
            q1,
            q3,
            name: row
                .get::<_, Option<String>>(2)
                .map_err(invalid)?
                .unwrap_or_default(),
            ce: optional_number(row, 3)?.abs() as f32,
            dwell: None,
        });
    }
    if transitions.is_empty() {
        return Err(invalid("WIFF2 MRM experiment has no transitions"));
    }
    Ok(transitions)
}

fn activation_method(parameters: Option<&[u8]>) -> io::Result<DissociationMethodTerm> {
    let default = DissociationMethodTerm::BeamTypeCollisionInducedDissociation;
    let Some(parameters) = parameters.filter(|p| !p.is_empty()) else {
        return Ok(default);
    };
    let run: Value = if parameters.starts_with(&[0x1f, 0x8b]) {
        serde_json::from_reader(GzDecoder::new(parameters))
    } else {
        serde_json::from_slice(parameters)
    }
    .map_err(invalid)?;
    let mode = run["Parameters"].as_array().and_then(|params| {
        params
            .iter()
            .find(|param| param["Key"].as_str() == Some("FragmentationMode"))
            .and_then(|param| param["Value"]["Value"].as_str())
    });
    if mode.is_some_and(|mode| mode.starts_with("EAD")) {
        Ok(DissociationMethodTerm::ElectronActivatedDissociation)
    } else {
        Ok(default)
    }
}

fn optional_number(row: &rusqlite::Row<'_>, col: usize) -> io::Result<f64> {
    Ok(row
        .get::<_, Option<f64>>(col)
        .map_err(invalid)?
        .unwrap_or_default())
}

pub(super) fn tof_payload(bytes: &[u8]) -> io::Result<&[u8]> {
    let mut len = 0u64;
    for (i, &byte) in bytes.iter().take(5).enumerate() {
        len |= u64::from(byte & 0x7f) << (7 * i);
        if byte & 0x80 == 0 {
            let end = usize::try_from(len + i as u64 + 1).map_err(invalid)?;
            let block = bytes
                .get(end..)
                .ok_or_else(|| invalid("truncated WIFF2 TOF preamble"))?;
            return block
                .strip_prefix(&TOF_MARKER)
                .ok_or_else(|| invalid("missing WIFF2 TOF marker"));
        }
    }
    Err(invalid("invalid WIFF2 TOF preamble length"))
}

#[cfg(test)]
mod tests {
    use super::{tof_payload, TOF_MARKER};

    #[test]
    fn locates_block_after_multibyte_preamble_length() {
        let mut frame = vec![0x80, 0x01];
        frame.extend([0; 128]);
        frame.extend(TOF_MARKER);
        frame.extend([1, 0, 0, 0, 0xff]);
        assert_eq!(tof_payload(&frame).unwrap(), [1, 0, 0, 0, 0xff]);
        assert!(tof_payload(&frame[..131]).is_err());
    }
}

pub(super) fn read_targeted_chromatograms(
    wiff: &mut super::WiffFile,
) -> io::Result<Vec<crate::spectrum::Chromatogram>> {
    use super::reader::{f32_array, f64_array};
    use crate::params::{ControlledVocabulary, Unit};
    use crate::spectrum::{
        ArrayType, BinaryArrayMap, Chromatogram, ChromatogramDescription, ChromatogramType,
        IsolationWindowState, Precursor, ScanPolarity,
    };

    let mut output = Vec::new();
    for si in 0..wiff.samples.len() {
        let sample = &wiff.samples[si];
        let number = sample.number;
        let info = sample.wiff2.as_ref().unwrap();
        let channels: Vec<_> = sample
            .experiments
            .iter()
            .enumerate()
            .filter_map(|(i, exp)| {
                let transitions = &info.transitions[i];
                let q1 = info.selected_ions[i];
                (q1.is_some() || !transitions.is_empty())
                    .then(|| (i + 1, q1, transitions.clone(), exp.positive()))
            })
            .collect();
        if channels.is_empty() {
            continue;
        }
        let scans: Vec<_> = info
            .scans
            .iter()
            .map(|scan| scan.experiment)
            .zip(sample.records.iter().copied())
            .collect();
        for (experiment, q1, transitions, positive) in channels {
            let mut time = Vec::new();
            let count = transitions.len().max(1);
            let mut traces = vec![Vec::new(); count];
            for (_, record) in scans.iter().filter(|(index, _)| *index == experiment) {
                time.push(record.time_ms / 60000.0);
                if record.size == 0 {
                    for trace in &mut traces {
                        trace.push(0.0);
                    }
                    continue;
                }
                if record.size as usize != count * size_of::<f32>() {
                    return Err(io::Error::new(
                        io::ErrorKind::Unsupported,
                        "WIFF2 targeted scan does not contain one float per transition",
                    ));
                }
                let bytes = wiff.read_block(record)?;
                for (trace, bytes) in traces.iter_mut().zip(bytes.chunks_exact(4)) {
                    trace.push(f32::from_le_bytes(bytes.try_into().unwrap()));
                }
            }
            if let Some(q1) = q1 {
                let mut precursor = Precursor::default();
                precursor.isolation_window.target = q1 as f32;
                precursor.isolation_window.flags = IsolationWindowState::Explicit;
                let desc = ChromatogramDescription {
                    id: format!(
                        "SIM SIC Q1={q1} sample={number} period=1 experiment={experiment} transition=0"
                    ),
                    index: 2 + output.len(),
                    ms_level: Some(1),
                    chromatogram_type: ChromatogramType::SelectedIonMonitoringChromatogram,
                    polarity: match positive {
                        Some(true) => ScanPolarity::Positive,
                        Some(false) => ScanPolarity::Negative,
                        None => ScanPolarity::Unknown,
                    },
                    params: vec![ControlledVocabulary::MS
                        .const_param_ident("selected ion monitoring chromatogram", 1001472).into()],
                    precursor: vec![precursor],
                    ..Default::default()
                };
                let mut arrays = BinaryArrayMap::default();
                arrays.add(f64_array(&ArrayType::TimeArray, Unit::Minute, &time)?);
                arrays.add(f32_array(
                    &ArrayType::IntensityArray,
                    Unit::DetectorCounts,
                    &traces[0],
                )?);
                output.push(Chromatogram::new(desc, arrays));
            } else {
                for (j, (transition, trace)) in transitions.iter().zip(traces).enumerate() {
                    output.push(transition.chromatogram(
                        output.len() + 2,
                        number,
                        experiment,
                        j,
                        positive,
                        &time,
                        &trace,
                    )?);
                }
            }
        }
    }
    Ok(output)
}
