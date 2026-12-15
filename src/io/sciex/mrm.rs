//! Targeted SIM and MRM chromatograms from Analyst acquisitions.
use std::io::{self, Read};

use crate::meta::DissociationMethodTerm;
use crate::params::{ControlledVocabulary, Unit};
use crate::prelude::*;
use crate::spectrum::{
    ArrayType, BinaryArrayMap, Chromatogram, ChromatogramDescription, ChromatogramType,
    IsolationWindow, IsolationWindowState, Precursor, Product, ScanPolarity, SelectedIon,
};

use super::reader::{f32_array, f64_array};
use super::wiff::{invalid, ExperimentKind, WiffFile};

#[derive(Clone, Debug)]
pub(super) struct Transition {
    pub q1: f32,
    pub q3: f32,
    pub ce: f32,
    pub dwell: Option<f32>,
    pub name: String,
}

struct Fields<'a>(&'a [u8]);

impl Fields<'_> {
    fn bytes(&mut self, n: usize) -> io::Result<&[u8]> {
        let (bytes, rest) = self
            .0
            .split_at_checked(n)
            .ok_or_else(|| invalid("truncated WIFF MRM stream"))?;
        self.0 = rest;
        Ok(bytes)
    }

    fn u16(&mut self) -> io::Result<u16> {
        Ok(u16::from_le_bytes(self.bytes(2)?.try_into().unwrap()))
    }

    fn u32(&mut self) -> io::Result<u32> {
        Ok(u32::from_le_bytes(self.bytes(4)?.try_into().unwrap()))
    }

    fn f32(&mut self) -> io::Result<f32> {
        Ok(f32::from_bits(self.u32()?))
    }

    fn f64(&mut self) -> io::Result<f64> {
        Ok(f64::from_le_bytes(self.bytes(8)?.try_into().unwrap()))
    }

    fn text(&mut self) -> io::Result<String> {
        let n = usize::from(self.u16()?);
        if n % 2 != 0 {
            return Err(invalid("invalid WIFF UTF-16 field length"));
        }
        let utf16: Vec<_> = self
            .bytes(n)?
            .chunks_exact(2)
            .map(|pair| u16::from_le_bytes([pair[0], pair[1]]))
            .collect();
        String::from_utf16(&utf16).map_err(invalid)
    }
}

fn transitions(bytes: &[u8], legacy: bool) -> io::Result<Vec<Transition>> {
    let mut fields = Fields(bytes);
    fields.bytes(36)?;
    let parameters = fields.u32()?;
    let mut transitions = Vec::new();
    while !fields.0.is_empty() {
        let q1 = fields.f32()?;
        fields.bytes(4)?;
        let q3 = fields.f32()?;
        let dwell = fields.f32()?;
        fields.bytes(4)?;
        let mut name = fields.text()?;
        if legacy && name.is_empty() {
            name = format!("{q1:.1} / {q3:.1}");
        }
        let mut ce = 0.0;
        for _ in 0..parameters {
            let param = fields.text()?;
            let start = fields.f32()?;
            fields.bytes(8)?;
            if param == "CE" {
                ce = start.abs();
            }
        }
        transitions.push(Transition {
            q1,
            q3,
            ce,
            name,
            dwell: legacy.then_some(dwell),
        });
    }
    Ok(transitions)
}

fn intensities(bytes: &[u8], count: usize) -> io::Result<Vec<f32>> {
    let mut values = Vec::with_capacity(count);
    let mut fields = Fields(bytes);
    while values.len() < count {
        let v = fields.f32()?;
        if !v.is_finite() {
            return Err(invalid("invalid WIFF MRM intensity"));
        }
        if v < 0.0 {
            let skip = (-v) as usize;
            if skip == 0 || skip > count - values.len() {
                return Err(invalid("invalid WIFF MRM zero run"));
            }
            values.resize(values.len() + skip, 0.0);
        } else {
            values.push(v);
        }
    }
    Ok(values)
}

fn stream(cfb: &mut cfb::CompoundFile<std::fs::File>, path: &str) -> io::Result<Vec<u8>> {
    let mut data = Vec::new();
    cfb.open_stream(path)?.read_to_end(&mut data)?;
    Ok(data)
}

fn chromatogram(
    description: ChromatogramDescription,
    time: &[f64],
    values: &[f32],
) -> io::Result<Chromatogram> {
    let mut arrays = BinaryArrayMap::default();
    arrays.add(f64_array(&ArrayType::TimeArray, Unit::Minute, time)?);
    arrays.add(f32_array(
        &ArrayType::IntensityArray,
        Unit::DetectorCounts,
        values,
    )?);
    Ok(Chromatogram::new(description, arrays))
}

fn isolation(target: f32) -> IsolationWindow {
    let mut window = IsolationWindow::default();
    window.target = target;
    window.flags = IsolationWindowState::Explicit;
    window
}

fn significant(value: f32) -> String {
    if value == 0.0 {
        return "0".into();
    }
    let places = (5 - value.abs().log10().floor() as i32).clamp(0, 9) as usize;
    let number = format!("{value:.places$}");
    if places == 0 {
        number
    } else {
        number.trim_end_matches('0').trim_end_matches('.').into()
    }
}

impl Transition {
    pub(super) fn chromatogram(
        &self,
        index: usize,
        number: usize,
        experiment: usize,
        j: usize,
        positive: Option<bool>,
        time: &[f64],
        trace: &[f32],
    ) -> io::Result<Chromatogram> {
        let mut precursor = Precursor {
            isolation_window: isolation(self.q1),
            ..Default::default()
        };
        precursor.add_ion(SelectedIon {
            mz: f64::from(self.q1),
            ..Default::default()
        });
        precursor.activation.energy = self.ce;
        precursor
            .activation
            .methods_mut()
            .push(DissociationMethodTerm::CollisionInducedDissociation);
        let prefix = if positive == Some(false) { "- " } else { "" };
        let mut id = format!(
            "{prefix}SRM SIC Q1={} Q3={} sample={number} period=1 experiment={} transition={j}",
            significant(self.q1),
            significant(self.q3),
            experiment
        );
        if let Some(dwell) = self.dwell {
            let dwell = significant(dwell);
            id.push_str(&format!(" start={dwell} end={dwell}"));
        }
        if self.ce != 0.0 {
            id.push_str(&format!(" ce={}", significant(self.ce)));
        }
        if !self.name.is_empty() {
            id.push_str(&format!(" name={}", self.name));
        }
        let description = ChromatogramDescription {
            id,
            index,
            ms_level: Some(2),
            chromatogram_type: ChromatogramType::SelectedReactionMonitoringChromatogram,
            polarity: match positive {
                Some(true) => ScanPolarity::Positive,
                Some(false) => ScanPolarity::Negative,
                None => ScanPolarity::Unknown,
            },
            params: vec![ControlledVocabulary::MS
                .const_param_ident("selected reaction monitoring chromatogram", 1001473)
                .into()],
            precursor: vec![precursor],
            products: vec![Product::new(isolation(self.q3))],
            ..Default::default()
        };
        chromatogram(description, time, trace)
    }

    fn sim_chromatogram(
        &self,
        index: usize,
        sample: usize,
        experiment: usize,
        transition: usize,
        positive: Option<bool>,
        time: &[f64],
        trace: &[f32],
    ) -> io::Result<Chromatogram> {
        let q1 = significant(self.q1);
        let prefix = if positive == Some(false) { "- " } else { "" };
        let mut id = format!(
            "{prefix}SIM SIC Q1={q1} sample={sample} period=1 experiment={experiment} transition={transition}"
        );
        let name = if !self.name.is_empty() {
            self.name.clone()
        } else if q1.contains('.') {
            q1
        } else {
            format!("{q1}.0")
        };
        id.push_str(&format!(" name={name}"));
        let kind = ChromatogramType::SelectedIonMonitoringChromatogram;
        chromatogram(
            ChromatogramDescription {
                id,
                index,
                ms_level: Some(1),
                chromatogram_type: kind,
                polarity: match positive {
                    Some(true) => ScanPolarity::Positive,
                    Some(false) => ScanPolarity::Negative,
                    None => ScanPolarity::Unknown,
                },
                precursor: vec![Precursor {
                    isolation_window: isolation(self.q1),
                    ..Default::default()
                }],
                ..Default::default()
            },
            time,
            trace,
        )
    }
}

pub(super) fn read_chromatograms(wiff: &mut WiffFile) -> io::Result<Vec<Chromatogram>> {
    if wiff.is_wiff2
        || !wiff.samples.iter().any(|sample| {
            sample.experiments.iter().any(|experiment| {
                matches!(
                    experiment.kind,
                    ExperimentKind::Other(4) | ExperimentKind::SelectedIonMonitoring
                )
            })
        })
    {
        return Ok(Vec::new());
    }
    let mut cfb = cfb::open(&wiff.path)?;
    let mut chromatograms = Vec::new();
    for sample_idx in 0..wiff.samples.len() {
        let sample = &wiff.samples[sample_idx];
        let number = sample.number;
        let experiments = sample.experiments.clone();
        let records = sample.records.clone();
        for (i, experiment) in experiments.iter().enumerate() {
            let sim = experiment.kind == ExperimentKind::SelectedIonMonitoring;
            if !sim && experiment.kind != ExperimentKind::Other(4) {
                continue;
            }
            let base = format!("/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment{i}");
            let extended = format!("{base}/MassRangeEx/MassRangeEx");
            let legacy = !cfb.is_stream(&extended);
            let method = if legacy {
                format!("{base}/MassRange/MassRange")
            } else {
                extended
            };
            let transitions = transitions(&stream(&mut cfb, &method)?, legacy)?;
            let mut time = Vec::new();
            let mut traces = vec![Vec::<f32>::new(); transitions.len()];
            let compact = records
                .iter()
                .skip(i)
                .step_by(experiments.len())
                .any(|record| record.size > 0 && (record.size as usize) < transitions.len() * 4);
            for (record, rec) in records
                .iter()
                .enumerate()
                .skip(i)
                .step_by(experiments.len())
            {
                let values = if rec.size == 0 {
                    vec![0.0; transitions.len()]
                } else {
                    intensities(
                        &wiff.read_legacy_targeted_block(rec, compact)?,
                        transitions.len(),
                    )?
                };
                time.push(rec.time_ms / 60000.0);
                wiff.samples[sample_idx].records[record].base_peak_intensity =
                    f64::from(values.iter().copied().fold(0.0, f32::max));
                for (trace, value) in traces.iter_mut().zip(values) {
                    trace.push(value);
                }
            }
            for (j, (transition, trace)) in transitions.iter().zip(traces).enumerate() {
                let index = chromatograms.len() + 2;
                let positive = experiment.positive();
                let trace = if sim {
                    transition.sim_chromatogram(index, number, i + 1, j, positive, &time, &trace)?
                } else {
                    transition.chromatogram(index, number, i + 1, j, positive, &time, &trace)?
                };
                chromatograms.push(trace);
            }
        }
        add_device_chromatograms(&mut cfb, number, &mut chromatograms)?;
    }
    Ok(chromatograms)
}

fn add_device_chromatograms(
    cfb: &mut cfb::CompoundFile<std::fs::File>,
    sample: usize,
    output: &mut Vec<Chromatogram>,
) -> io::Result<()> {
    let prefix = format!("/SampleSubtree/Sample{sample}/Devices");
    if !cfb.is_storage(&prefix) {
        return Ok(());
    }
    let mut paths: Vec<_> = cfb
        .read_storage(&prefix)?
        .filter(|e| e.is_storage())
        .filter_map(|e| e.name().strip_prefix("Device_")?.parse::<usize>().ok())
        .collect();
    paths.sort_unstable();
    let mut channel = 0;
    for device in paths {
        let channel_path = format!("{prefix}/Device_{device}/Channel");
        let data_path = format!("{prefix}/Device_{device}/DevData");
        if !cfb.is_stream(&channel_path) || !cfb.is_stream(&data_path) {
            continue;
        }
        let header = stream(cfb, &channel_path)?;
        let data = stream(cfb, &data_path)?;
        let mut fields = Fields(&header);
        fields.bytes(36)?;
        let count = usize::from(fields.u16()?);
        let mut values = Fields(&data);
        values.bytes(32)?;
        if count == 0 {
            continue;
        }
        let mut traces = vec![Vec::new(); count];
        while !values.0.is_empty() {
            for trace in &mut traces {
                trace.push(values.f64()? as f32);
            }
        }
        for trace in traces {
            fields.bytes(4)?;
            let name = fields.text()?;
            let unit = fields.text()?;
            let hz = fields.f64()?;
            fields.bytes(14)?;
            if hz <= 0.0 || !hz.is_finite() {
                return Err(invalid("invalid WIFF device sampling rate"));
            }
            channel += 1;
            let name = name.trim();
            let name = if name.starts_with("Agilent Pump Pressure") && unit == "psi" {
                format!("Agilent Pump - {name}")
            } else {
                name.to_owned()
            };
            let times: Vec<_> = (0..trace.len()).map(|i| i as f64 / (hz * 60.0)).collect();
            let description = ChromatogramDescription {
                id: format!("{name} (channel {channel})"),
                index: output.len() + 2,
                chromatogram_type: match unit.as_str() {
                    "(psi)" | "psi" => ChromatogramType::PressureChromatogram,
                    "(nL/min)" => ChromatogramType::FlowRateChromatogram,
                    _ => ChromatogramType::Unknown,
                },
                ..Default::default()
            };
            output.push(chromatogram(description, &times, &trace)?);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{intensities, significant};

    #[test]
    fn expands_zero_runs_and_stops_at_transition_count() {
        let block: Vec<_> = [-2.01f32, 50.0, -1.01, -4.01]
            .into_iter()
            .flat_map(f32::to_le_bytes)
            .collect();
        assert_eq!(intensities(&block, 4).unwrap(), [0.0, 0.0, 50.0, 0.0]);
        assert!(intensities(&block, 3).is_ok());
        assert!(intensities(&block, 1).is_err());
        assert_eq!(significant(1016.526), "1016.53");
        assert_eq!(significant(26.4), "26.4");
    }
}
