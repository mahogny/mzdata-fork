//! Reader for SCIEX `.wiff` and `.wiff2` files.
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read};
use std::marker::PhantomData;
use std::path::{Path, PathBuf};

use mzpeaks::{CentroidPeak, DeconvolutedPeak};

use crate::io::{traits::ChromatogramSource, DetailLevel, MassSpectrometryFormat, OffsetIndex};
use crate::meta::{
    DataProcessing, DissociationMethodTerm, FileDescription, InstrumentConfiguration, MassSpectrometryRun, Sample,
    Software, SourceFile,
};
use crate::params::{ControlledVocabulary, Unit};
use crate::prelude::*;
use crate::spectrum::{
    ArrayType, BinaryArrayMap, BinaryDataArrayType, Chromatogram, ChromatogramDescription, ChromatogramType,
    DataArray, IsolationWindowState, MultiLayerSpectrum, Precursor, ScanPolarity, ScanWindow, SelectedIon,
    SignalContinuity,
};
use crate::Param;

use super::wiff::{invalid, scan_path_for, ExperimentKind, WiffFile};

const CFB_MAGIC: [u8; 8] = [0xd0, 0xcf, 0x11, 0xe0, 0xa1, 0xb1, 0x1a, 0xe1];

/// Blocks at most this large are decoded when the file is opened, to drop
/// scans without signal as the vendor library does. Larger blocks have
/// always held signal.
const SMALL_BLOCK: u32 = 32;

/// Whether `path` is a legacy SCIEX `.wiff` file with its `.wiff.scan`.
pub fn is_sciex_wiff<P: AsRef<Path>>(path: P) -> bool {
    let path = path.as_ref();
    if !path.is_file() {
        return false;
    }
    let mut magic = [0u8; 8];
    let ok = File::open(path).and_then(|mut f| f.read_exact(&mut magic)).is_ok();
    ok && magic == CFB_MAGIC && scan_path_for(path).is_some()
}

#[derive(Debug, Clone, Copy)]
struct Entry {
    sample: usize,
    record: usize,
    cycle: usize,
    experiment: usize,
}

/// A reader for SCIEX `.wiff` or `.wiff2` with its `.wiff.scan` companion.
///
/// Spectra are reported in acquisition order with ProteoWizard's native ids
/// (`sample=1 period=1 cycle=3 experiment=1`), as profile spectra.
pub struct SciexReaderType<C: CentroidLike + From<CentroidPeak> = CentroidPeak, D: DeconvolutedCentroidLike = DeconvolutedPeak> {
    pub detail_level: DetailLevel,
    path: PathBuf,
    wiff: WiffFile,
    entries: Vec<Entry>,
    targeted_chromatograms: Vec<Chromatogram>,
    index: usize,
    spectrum_index: OffsetIndex,
    file_description: FileDescription,
    instrument_configurations: HashMap<u32, InstrumentConfiguration>,
    softwares: Vec<Software>,
    samples: Vec<Sample>,
    data_processings: Vec<DataProcessing>,
    ms_run: MassSpectrometryRun,
    _c: PhantomData<C>,
    _d: PhantomData<D>,
}

/// [`SciexReaderType`] with the default peak types.
pub type SciexReader = SciexReaderType<CentroidPeak, DeconvolutedPeak>;

fn sciex_format(wiff2: bool) -> MassSpectrometryFormat {
    if wiff2 { MassSpectrometryFormat::SciexWiff2 } else { MassSpectrometryFormat::SciexWiff }
}

fn native_id(sample: usize, cycle: usize, experiment: usize) -> String {
    format!("sample={sample} period=1 cycle={cycle} experiment={experiment}")
}

pub(super) fn f64_array(kind: &ArrayType, unit: Unit, values: &[f64]) -> io::Result<DataArray> {
    let mut a = DataArray::from_name_type_size(
        kind,
        BinaryDataArrayType::Float64,
        values.len() * BinaryDataArrayType::Float64.size_of(),
    );
    a.unit = unit;
    a.extend(values).map_err(|e| invalid(e.to_string()))?;
    Ok(a)
}

pub(super) fn f32_array(kind: &ArrayType, unit: Unit, values: &[f32]) -> io::Result<DataArray> {
    let mut a = DataArray::from_name_type_size(
        kind,
        BinaryDataArrayType::Float32,
        values.len() * BinaryDataArrayType::Float32.size_of(),
    );
    a.unit = unit;
    a.extend(values).map_err(|e| invalid(e.to_string()))?;
    Ok(a)
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> SciexReaderType<C, D> {
    pub fn new<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let path = path.as_ref().to_path_buf();
        let mut wiff = WiffFile::open(&path)?;
        let targeted_chromatograms = if wiff.is_wiff2 {
            super::wiff2::read_targeted_chromatograms(&mut wiff)?
        } else {
            super::mrm::read_chromatograms(&mut wiff)?
        };
        let mut entries = Vec::new();
        let mut skipped_kinds = HashMap::new();
        for (si, sample) in wiff.samples.clone().iter().enumerate() {
            if sample.calibration.is_none() && !wiff.is_wiff2 && !sample.experiments.iter().any(|e| matches!(e.kind, ExperimentKind::Other(4) | ExperimentKind::SelectedIonMonitoring)) {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    format!(
                        "{}: sample {} has no TOF calibration; only TOF data are supported",
                        path.display(),
                        sample.number
                    ),
                ));
            }
            for (ri, rec) in sample.records.iter().enumerate() {
                if rec.size <= 4 {
                    continue;
                }
                let (cycle, experiment) = sample.cycle_experiment(ri);
                let Some(exp) = sample.experiments.get(experiment - 1) else { continue };
                if exp.kind.ms_level().is_none() {
                    if matches!(exp.kind, ExperimentKind::MultipleReactionMonitoring | ExperimentKind::SelectedIonMonitoring) {
                        continue;
                    }
                    *skipped_kinds.entry(exp.kind).or_insert(0usize) += 1;
                    continue;
                }
                if exp.kind == ExperimentKind::QuadrupoleProductIon && rec.tic == 0.0 {
                    continue;
                }
                if exp.kind != ExperimentKind::QuadrupoleProductIon && sample.calibration.is_none() {
                    continue;
                }
                if !wiff.is_wiff2 && rec.size <= SMALL_BLOCK && !wiff.read_tof_block(rec)?.has_signal() {
                    continue;
                }
                entries.push(Entry { sample: si, record: ri, cycle, experiment });
            }
        }
        for (kind, n) in skipped_kinds {
            log::warn!("{}: {n} scans of unsupported experiment type {kind:?} skipped", path.display());
        }

        let mut spectrum_index = OffsetIndex::new("spectrum".to_string());
        for (i, e) in entries.iter().enumerate() {
            let number = wiff.samples[e.sample].number;
            spectrum_index.insert(native_id(number, e.cycle, e.experiment), i as u64);
        }

        let mut contents: Vec<Param> = Vec::new();
        let levels: Vec<u8> = wiff
            .samples
            .iter()
            .flat_map(|s| s.experiments.iter().filter_map(|e| e.kind.ms_level()))
            .collect();
        if levels.contains(&1) {
            contents.push(ControlledVocabulary::MS.const_param_ident("MS1 spectrum", 1000579).into());
        }
        if levels.iter().any(|l| *l > 1) {
            contents.push(ControlledVocabulary::MS.const_param_ident("MSn spectrum", 1000580).into());
        }
        let name = path.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
        let parent = path.canonicalize()?.parent().map(|p| p.display().to_string()).unwrap_or_default();
        let mut sf = SourceFile {
            id: name.clone(),
            name,
            location: format!("file://{parent}"),
            file_format: sciex_format(wiff.is_wiff2).as_param(),
            id_format: Some(ControlledVocabulary::MS.const_param_ident("WIFF nativeID format", 1000770).into()),
            ..Default::default()
        };
        sf.add_param(ControlledVocabulary::MS.param_val(1000569, "SHA-1", crate::io::utils::checksum_file(&path)?));
        let file_description = FileDescription::new(contents, vec![sf]);

        let mut ic = InstrumentConfiguration { id: 0, ..Default::default() };
        ic.add_param(ControlledVocabulary::MS.const_param_ident("SCIEX instrument model", 1000121).into());
        let (software, accession) = if wiff.is_wiff2 { ("SCIEX OS", 1003446) } else { ("Analyst", 1000551) };
        ic.software_reference = software.to_string();
        let sw = Software::new(
            software.to_string(),
            String::new(),
            vec![ControlledVocabulary::MS.const_param_ident(software, accession).into()],
        );
        let ms_run = MassSpectrometryRun {
            id: path.file_stem().map(|s| s.to_string_lossy().to_string()),
            default_instrument_id: Some(0),
            ..Default::default()
        };
        let samples = wiff.samples.iter().filter_map(|sample| {
            let info = sample.wiff2.as_ref()?;
            let number = sample.number;
            let mut metadata = Sample::new(format!("sample={number}"), info.name.clone(), Vec::new());
            metadata.add_param(ControlledVocabulary::MS.param_val(1000001, "sample number", number as i64));
            Some(metadata)
        }).collect();
        Ok(Self {
            detail_level: DetailLevel::Full,
            path,
            wiff,
            entries,
            targeted_chromatograms,
            index: 0,
            spectrum_index,
            file_description,
            instrument_configurations: HashMap::from([(0, ic)]),
            softwares: vec![sw],
            samples,
            data_processings: Vec::new(),
            ms_run,
            _c: PhantomData,
            _d: PhantomData,
        })
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// The SCIEX input format identified when the reader was opened.
    pub fn format(&self) -> MassSpectrometryFormat {
        sciex_format(self.wiff.is_wiff2)
    }

    /// The parsed container.
    pub fn wiff(&self) -> &WiffFile {
        &self.wiff
    }

    fn scan_time(&self, index: usize) -> f64 {
        let e = &self.entries[index];
        self.wiff.samples[e.sample].records[e.record].time_ms / 60000.0
    }

    pub fn get_spectrum(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
        match self.read_spectrum(index) {
            Ok(s) => Some(s),
            Err(e) => {
                log::error!("Failed to read SCIEX spectrum at index {index}: {e}");
                None
            }
        }
    }

    fn read_spectrum(&mut self, index: usize) -> io::Result<MultiLayerSpectrum<C, D>> {
        let e = *self
            .entries
            .get(index)
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, format!("spectrum index {index} out of range")))?;
        let sample = &self.wiff.samples[e.sample];
        let rec = sample.records[e.record];
        let exp = sample.experiments[e.experiment - 1].clone();
        let ms_level = exp.kind.ms_level().unwrap();
        let wiff2 = sample.wiff2.as_ref();
        let scan_info = wiff2.map(|info| info.scans[e.record]);
        let precursor_mz = match scan_info {
            Some(info) => (info.precursor > 0.0).then_some(info.precursor),
            None => sample.precursor_mz(e.cycle, e.experiment),
        };
        let acquisition_window = match wiff2 {
            Some(info) => info.windows[e.experiment - 1],
            None => sample.swath_window(e.experiment),
        };
        let calibration = sample.calibration_for(e.record);
        let number = sample.number;

        let mut spec = MultiLayerSpectrum::<C, D>::default();
        let desc = &mut spec.description;
        desc.index = index;
        desc.id = native_id(number, e.cycle, e.experiment);
        desc.ms_level = ms_level;
        desc.polarity = match exp.positive() {
            Some(true) => ScanPolarity::Positive,
            Some(false) => ScanPolarity::Negative,
            None => ScanPolarity::Unknown,
        };
        desc.signal_continuity = SignalContinuity::Profile;
        let kind: Param = if ms_level == 1 {
            ControlledVocabulary::MS.const_param_ident("MS1 spectrum", 1000579).into()
        } else {
            ControlledVocabulary::MS.const_param_ident("MSn spectrum", 1000580).into()
        };
        desc.add_param(kind);
        let scan = desc.acquisition.first_scan_mut().unwrap();
        scan.start_time = rec.time_ms / 60000.0;
        scan.instrument_configuration_id = 0;
        scan.scan_windows.push(ScanWindow::new(exp.scan_low as f32, exp.scan_high as f32));
        if ms_level > 1 {
            let mut prec = Precursor::default();
            if let Some((low, high)) = acquisition_window {
                let mid = (low + high) / 2.0;
                prec.add_ion(SelectedIon { mz: mid, ..Default::default() });
                prec.isolation_window.target = mid as f32;
                prec.isolation_window.lower_bound = low as f32;
                prec.isolation_window.upper_bound = high as f32;
                prec.isolation_window.flags = IsolationWindowState::Complete;
            } else if let Some(mz) = precursor_mz {
                let charge = scan_info.map(|s| s.charge).filter(|&charge| charge != 0);
                prec.add_ion(SelectedIon { mz, charge, ..Default::default() });
                prec.isolation_window.target = mz as f32;
                match exp.isolation_half_width() {
                    Some(w) => {
                        prec.isolation_window.lower_bound = (mz - w) as f32;
                        prec.isolation_window.upper_bound = (mz + w) as f32;
                        prec.isolation_window.flags = IsolationWindowState::Complete;
                    }
                    None => prec.isolation_window.flags = IsolationWindowState::Explicit,
                }
            }
            let method = wiff2.map_or(DissociationMethodTerm::BeamTypeCollisionInducedDissociation, |sample| {
                sample.activation[e.experiment - 1]
            });
            prec.activation.methods_mut().push(method);
            if let Some(ce) = scan_info.map(|info| info.ce.abs()).or_else(|| exp.collision_energy()) {
                prec.activation.energy = ce;
            }
            desc.precursor.push(prec);
        }

        if !matches!(self.detail_level, DetailLevel::MetadataOnly) {
            let (mz, intensity) = if exp.kind == ExperimentKind::QuadrupoleProductIon {
                super::grid::profile(&self.wiff.read_block(&rec)?)?
            } else {
            let calibration = calibration.ok_or_else(|| invalid("missing SCIEX TOF calibration"))?;
            let block = self.wiff.read_tof_block(&rec)?;
            let mut points = block.profile();
            if scan_info.is_some() {
                if let (Some(&(first, _)), Some(&(last, _))) = (points.first(), points.last()) {
                    if let Some(before) = first.checked_sub(1) {
                        points.insert(0, (before, 0));
                    }
                    points.push((last + 1, 0));
                }
            }
            let mz: Vec<f64> = points.iter().map(|(p, _)| calibration.mz(block.start, exp.step, *p)).collect();
            let intensity: Vec<f32> = points.iter().map(|(_, v)| *v as f32).collect();
            (mz, intensity)
            };
            let mut arrays = BinaryArrayMap::default();
            arrays.add(f64_array(&ArrayType::MZArray, Unit::MZ, &mz)?);
            arrays.add(f32_array(&ArrayType::IntensityArray, Unit::DetectorCounts, &intensity)?);
            spec.arrays = Some(arrays);
            spec.update_summaries();
        }
        Ok(spec)
    }

    /// The total ion current (`bpc == false`) or base peak chromatogram of
    /// a sample, as the vendor library reports them: one point per
    /// `Idx` record of every complete cycle, scans not acquired included,
    /// from the values the instrument stored with each scan.
    fn summary_chromatogram(&self, sample_index: usize, bpc: bool, index: usize) -> io::Result<Chromatogram> {
        let (id, kind, term): (&str, ChromatogramType, Param) = if bpc {
            (
                "BPC",
                ChromatogramType::BasePeakChromatogram,
                ControlledVocabulary::MS.const_param_ident("basepeak chromatogram", 1000628).into(),
            )
        } else {
            (
                "TIC",
                ChromatogramType::TotalIonCurrentChromatogram,
                ControlledVocabulary::MS.const_param_ident("total ion current chromatogram", 1000235).into(),
            )
        };
        let sample = self.wiff.samples.get(sample_index).ok_or_else(|| invalid("no samples"))?;
        let mut desc = ChromatogramDescription {
            id: if sample_index == 0 { id.to_owned() } else { format!("{id} sample={}", sample.number) },
            index,
            chromatogram_type: kind,
            ..Default::default()
        };
        desc.add_param(term);
        let n_exp = sample.experiments.len().max(1);
        let complete = sample.records.len() / n_exp * n_exp;
        let records = if self.wiff.is_wiff2 { &sample.records[..] } else { &sample.records[..complete] };
        let times: Vec<f64> = records.iter().map(|r| r.time_ms / 60000.0).collect();
        // The summary fields of scans not acquired can hold leftover values
        // (a base peak of 1). The vendor library reports 0 for an empty
        // record inside the scan file, but keeps the stored values of one
        // whose offset lies past its end (seen at the end of a ZenoTOF run).
        let values: Vec<f32> = records
            .iter()
            .map(|r| {
                if !self.wiff.is_wiff2 && r.size == 0 && self.wiff.in_scan_file(r) {
                    0.0
                } else if bpc {
                    r.base_peak_intensity as f32
                } else {
                    r.tic as f32
                }
            })
            .collect();
        let mut arrays = BinaryArrayMap::default();
        arrays.add(f64_array(&ArrayType::TimeArray, Unit::Minute, &times)?);
        arrays.add(f32_array(&ArrayType::IntensityArray, Unit::DetectorCounts, &values)?);
        Ok(Chromatogram::new(desc, arrays))
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> Iterator for SciexReaderType<C, D> {
    type Item = MultiLayerSpectrum<C, D>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.index < self.len() {
            let s = self.get_spectrum(self.index);
            self.index += 1;
            s
        } else {
            None
        }
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> SpectrumSource<C, D, MultiLayerSpectrum<C, D>>
    for SciexReaderType<C, D>
{
    fn detail_level(&self) -> &DetailLevel {
        &self.detail_level
    }

    fn set_detail_level(&mut self, detail_level: DetailLevel) {
        self.detail_level = detail_level;
    }

    fn reset(&mut self) {
        self.index = 0;
    }

    fn get_spectrum_by_id(&mut self, id: &str) -> Option<MultiLayerSpectrum<C, D>> {
        let i = self.spectrum_index.get(id)?;
        self.get_spectrum(i as usize)
    }

    fn get_spectrum_by_index(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
        self.get_spectrum(index)
    }

    fn get_index(&self) -> &OffsetIndex {
        &self.spectrum_index
    }

    fn set_index(&mut self, index: OffsetIndex) {
        self.spectrum_index = index;
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike>
    RandomAccessSpectrumIterator<C, D, MultiLayerSpectrum<C, D>> for SciexReaderType<C, D>
{
    fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
        match self.spectrum_index.get(id) {
            Some(i) => {
                self.index = i as usize;
                Ok(self)
            }
            None => Err(SpectrumAccessError::SpectrumIdNotFound(id.to_string())),
        }
    }

    fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError> {
        if index < self.len() {
            self.index = index;
            Ok(self)
        } else {
            Err(SpectrumAccessError::SpectrumIndexNotFound(index))
        }
    }

    fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
        match (0..self.len()).find(|i| self.scan_time(*i) >= time) {
            Some(i) => {
                self.index = i;
                Ok(self)
            }
            None => Err(SpectrumAccessError::SpectrumNotFound),
        }
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MSDataFileMetadata for SciexReaderType<C, D> {
    fn data_processings(&self) -> &Vec<DataProcessing> {
        &self.data_processings
    }
    fn instrument_configurations(&self) -> &HashMap<u32, InstrumentConfiguration> {
        &self.instrument_configurations
    }
    fn file_description(&self) -> &FileDescription {
        &self.file_description
    }
    fn softwares(&self) -> &Vec<Software> {
        &self.softwares
    }
    fn data_processings_mut(&mut self) -> &mut Vec<DataProcessing> {
        &mut self.data_processings
    }
    fn instrument_configurations_mut(&mut self) -> &mut HashMap<u32, InstrumentConfiguration> {
        &mut self.instrument_configurations
    }
    fn file_description_mut(&mut self) -> &mut FileDescription {
        &mut self.file_description
    }
    fn softwares_mut(&mut self) -> &mut Vec<Software> {
        &mut self.softwares
    }
    fn spectrum_count_hint(&self) -> Option<u64> {
        Some(self.len() as u64)
    }
    fn run_description(&self) -> Option<&MassSpectrometryRun> {
        Some(&self.ms_run)
    }
    fn run_description_mut(&mut self) -> Option<&mut MassSpectrometryRun> {
        Some(&mut self.ms_run)
    }
    fn samples(&self) -> &Vec<Sample> {
        &self.samples
    }
    fn samples_mut(&mut self) -> &mut Vec<Sample> {
        &mut self.samples
    }
    fn source_file_name(&self) -> Option<&str> {
        self.path.file_name().and_then(|s| s.to_str())
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> ChromatogramSource for SciexReaderType<C, D> {
    fn get_chromatogram_by_id(&mut self, id: &str) -> Option<Chromatogram> {
        match id {
            "TIC" => self.get_chromatogram_by_index(0),
            "BPC" => self.get_chromatogram_by_index(1),
            _ => {
                if let Some((kind, number)) = id.split_once(" sample=") {
                    if matches!(kind, "TIC" | "BPC") {
                        let number = number.parse::<usize>().ok()?;
                        let sample = self.wiff.samples.iter().position(|s| s.number == number)?;
                        let bpc = usize::from(kind == "BPC");
                        let index = if sample == 0 {
                            bpc
                        } else {
                            self.targeted_chromatograms.len() + 2 * sample + bpc
                        };
                        return self.get_chromatogram_by_index(index);
                    }
                }
                self.targeted_chromatograms.iter().find(|c| c.id() == id).cloned()
            }
        }
    }

    fn get_chromatogram_by_index(&mut self, index: usize) -> Option<Chromatogram> {
        let (sample, bpc) = if index < 2 {
            (0, index == 1)
        } else if let Some(chromatogram) = self.targeted_chromatograms.get(index - 2) {
            return Some(chromatogram.clone());
        } else if index < self.count_chromatograms() {
            let summary_index = index - self.targeted_chromatograms.len();
            (summary_index / 2, summary_index % 2 == 1)
        } else {
            return None;
        };
        match self.summary_chromatogram(sample, bpc, index) {
            Ok(c) => Some(c),
            Err(e) => {
                log::error!("Failed to build a SCIEX chromatogram: {e}");
                None
            }
        }
    }

    fn count_chromatograms(&self) -> usize {
        2 * self.wiff.samples.len() + self.targeted_chromatograms.len()
    }

}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MZFileReader<C, D, MultiLayerSpectrum<C, D>>
    for SciexReaderType<C, D>
{
    fn construct_index_from_stream(&mut self) -> u64 {
        self.len() as u64
    }

    /// The reader needs a path to find the `.wiff.scan` file.
    fn open_file(_source: File) -> io::Result<Self> {
        Err(io::Error::new(io::ErrorKind::Unsupported, "open SCIEX .wiff files by path"))
    }

    fn open_path<P>(path: P) -> io::Result<Self>
    where
        P: Into<PathBuf> + Clone,
    {
        Self::new(path.into())
    }
}
