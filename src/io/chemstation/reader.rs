//! Reader for Agilent ChemStation MSD data (`.D` directories or single
//! `.MS` files).
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{self, Read};
use std::marker::PhantomData;
use std::path::{Path, PathBuf};

use mzpeaks::{peak_set::PeakSetVec, CentroidPeak, DeconvolutedPeak, MZ};

use crate::io::{traits::ChromatogramSource, DetailLevel, OffsetIndex};
use crate::meta::{
    DataProcessing, FileDescription, InstrumentConfiguration, MassSpectrometryRun, Sample, Software, SourceFile,
};
use crate::params::{ControlledVocabulary, Unit};
use crate::prelude::*;
use crate::spectrum::{
    ArrayType, BinaryArrayMap, BinaryDataArrayType, Chromatogram, ChromatogramDescription, ChromatogramType,
    DataArray, MultiLayerSpectrum, SignalContinuity,
};
use crate::Param;

use super::ms::{invalid, sniff, MsFile, MsKind};

/// The MSD data files of a `.D` directory, or the file itself.
fn data_files(path: &Path) -> io::Result<Vec<PathBuf>> {
    if !path.is_dir() {
        return Ok(if is_ms_file(path) { vec![path.to_path_buf()] } else { Vec::new() });
    }
    let mut files: Vec<PathBuf> = fs::read_dir(path)?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.is_file() && p.extension().is_some_and(|e| e.eq_ignore_ascii_case("ms")) && is_ms_file(p))
        .collect();
    files.sort();
    Ok(files)
}

fn is_ms_file(path: &Path) -> bool {
    let mut head = [0u8; 64];
    File::open(path).and_then(|mut f| f.read_exact(&mut head)).is_ok() && sniff(&head).is_some()
}

/// Whether `path` is an Agilent ChemStation MSD data file, or a directory
/// holding one.
pub fn is_chemstation<P: AsRef<Path>>(path: P) -> bool {
    data_files(path.as_ref()).is_ok_and(|f| !f.is_empty())
}

/// A spectrum: file and record.
#[derive(Debug, Clone, Copy)]
struct Entry {
    file: usize,
    record: usize,
}

/// An Agilent ChemStation MSD reader.
///
/// A `.D` directory may hold several data files (for example `data.ms`
/// and `dataSim.ms`, or `MSD1.MS` to `MSD4.MS`); their scans are merged in
/// retention time order and numbered from 1 in that order.
pub struct ChemStationReaderType<C: CentroidLike + From<CentroidPeak> = CentroidPeak, D: DeconvolutedCentroidLike = DeconvolutedPeak> {
    pub detail_level: DetailLevel,
    path: PathBuf,
    files: Vec<MsFile>,
    entries: Vec<Entry>,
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

/// [`ChemStationReaderType`] with the default peak types.
pub type ChemStationReader = ChemStationReaderType<CentroidPeak, DeconvolutedPeak>;

fn native_id(index: usize) -> String {
    format!("scan={}", index + 1)
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> ChemStationReaderType<C, D> {
    pub fn new<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let path = path.as_ref().to_path_buf();
        let names = data_files(&path)?;
        if names.is_empty() {
            return Err(invalid(format!("{}: no ChemStation MS data file", path.display())));
        }
        let files = names.iter().map(MsFile::open).collect::<io::Result<Vec<_>>>()?;
        let mut entries: Vec<Entry> = files
            .iter()
            .enumerate()
            .flat_map(|(f, m)| (0..m.len()).map(move |r| Entry { file: f, record: r }))
            .collect();
        entries.sort_by_key(|e| (files[e.file].records[e.record].time_ms, e.file, e.record));
        let mut spectrum_index = OffsetIndex::new("spectrum".to_string());
        for i in 0..entries.len() {
            spectrum_index.insert(native_id(i), i as u64);
        }

        let mut contents: Vec<Param> = Vec::new();
        let any = |sim: bool| files.iter().any(|f| f.records.iter().any(|r| r.is_sim() == sim));
        if any(false) {
            contents.push(ControlledVocabulary::MS.const_param_ident("MS1 spectrum", 1000579).into());
        }
        if any(true) {
            contents.push(ControlledVocabulary::MS.const_param_ident("SIM spectrum", 1000582).into());
        }
        let mut source_files = Vec::new();
        for f in &files {
            let name = f.path.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
            let parent = f.path.canonicalize()?.parent().map(|p| p.display().to_string()).unwrap_or_default();
            let mut sf = SourceFile {
                id: name.clone(),
                name,
                location: format!("file://{parent}"),
                file_format: Some(ControlledVocabulary::MS.const_param_ident("mass spectrometer file format", 1000560).into()),
                id_format: Some(ControlledVocabulary::MS.const_param_ident("scan number only nativeID format", 1000776).into()),
                ..Default::default()
            };
            sf.add_param(ControlledVocabulary::MS.param_val(1000569, "SHA-1", crate::io::utils::checksum_file(&f.path)?));
            source_files.push(sf);
        }
        let file_description = FileDescription::new(contents, source_files);

        let first = &files[0];
        let mut ic = InstrumentConfiguration { id: 0, ..Default::default() };
        ic.add_param(ControlledVocabulary::MS.const_param_ident("Agilent instrument model", 1000490).into());
        if !first.instrument.is_empty() {
            ic.add_param(Param::new_key_value("instrument name", first.instrument.clone()));
        }
        ic.software_reference = "ChemStation".to_string();
        let sw = Software::new(
            "ChemStation".to_string(),
            String::new(),
            vec![ControlledVocabulary::MS.const_param_ident("ChemStation", 1004035).into()],
        );
        let stem = if path.is_dir() { path.file_name() } else { path.parent().and_then(|p| p.file_name()) };
        let ms_run = MassSpectrometryRun {
            id: stem.map(|s| s.to_string_lossy().trim_end_matches(".D").trim_end_matches(".d").to_string()),
            default_instrument_id: Some(0),
            ..Default::default()
        };
        let samples = if first.sample_name.is_empty() {
            Vec::new()
        } else {
            vec![Sample::new(first.sample_name.clone(), Some(first.sample_name.clone()), Vec::new())]
        };
        Ok(Self {
            detail_level: DetailLevel::Full,
            path,
            files,
            entries,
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

    /// The data files read.
    pub fn files(&self) -> &[MsFile] {
        &self.files
    }

    fn time(&self, index: usize) -> f64 {
        let e = self.entries[index];
        self.files[e.file].records[e.record].time_ms as f64 / 60000.0
    }

    pub fn get_spectrum(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
        match self.read_spectrum(index) {
            Ok(s) => Some(s),
            Err(e) => {
                log::error!("Failed to read ChemStation spectrum at index {index}: {e}");
                None
            }
        }
    }

    fn read_spectrum(&self, index: usize) -> io::Result<MultiLayerSpectrum<C, D>> {
        let e = *self
            .entries
            .get(index)
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, format!("spectrum index {index} out of range")))?;
        let file = &self.files[e.file];
        let rec = file.records[e.record];
        let mut spec = MultiLayerSpectrum::<C, D>::default();
        let desc = &mut spec.description;
        desc.index = index;
        desc.id = native_id(index);
        desc.ms_level = 1;
        desc.signal_continuity = SignalContinuity::Centroid;
        let kind: Param = if rec.is_sim() {
            ControlledVocabulary::MS.const_param_ident("SIM spectrum", 1000582).into()
        } else {
            ControlledVocabulary::MS.const_param_ident("MS1 spectrum", 1000579).into()
        };
        desc.add_param(kind);
        if file.kind == MsKind::Lc && rec.signal() > 0 {
            desc.add_param(Param::new_key_value("signal", format!("MSD{}", rec.signal())));
        }
        let scan = desc.acquisition.first_scan_mut().unwrap();
        scan.start_time = rec.time_ms as f64 / 60000.0;
        scan.instrument_configuration_id = 0;
        if !matches!(self.detail_level, DetailLevel::MetadataOnly) {
            let (mz, ab) = file.read_scan(e.record)?;
            let peaks: Vec<C> = mz.iter().zip(ab.iter()).map(|(m, i)| C::from(CentroidPeak::new(*m, *i, 0))).collect();
            spec.peaks = Some(PeakSetVec::<C, MZ>::from(peaks));
            spec.update_summaries();
            // the instrument's total ion current, of the abundances before
            // they were compressed
            if let Some(p) = spec.description.params_mut().iter_mut().find(|p| p.accession == Some(1000285)) {
                p.value = (rec.tic as f64).into();
            }
        }
        Ok(spec)
    }

    fn build_chromatogram(&self, index: usize) -> io::Result<Chromatogram> {
        if index != 0 {
            return Err(invalid("chromatogram index out of range"));
        }
        let times: Vec<f64> = (0..self.len()).map(|i| self.time(i)).collect();
        let ints: Vec<f32> = self.entries.iter().map(|e| self.files[e.file].records[e.record].tic as f32).collect();
        let mut arrays = BinaryArrayMap::default();
        let mut t = DataArray::from_name_type_size(
            &ArrayType::TimeArray,
            BinaryDataArrayType::Float64,
            times.len() * BinaryDataArrayType::Float64.size_of(),
        );
        t.unit = Unit::Minute;
        t.extend(&times).map_err(|e| invalid(e.to_string()))?;
        arrays.add(t);
        let mut i = DataArray::from_name_type_size(
            &ArrayType::IntensityArray,
            BinaryDataArrayType::Float32,
            ints.len() * BinaryDataArrayType::Float32.size_of(),
        );
        i.unit = Unit::DetectorCounts;
        i.extend(&ints).map_err(|e| invalid(e.to_string()))?;
        arrays.add(i);
        let mut desc = ChromatogramDescription { id: "TIC".to_string(), index, ms_level: None, ..Default::default() };
        desc.chromatogram_type = ChromatogramType::TotalIonCurrentChromatogram;
        Ok(Chromatogram::new(desc, arrays))
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> Iterator for ChemStationReaderType<C, D> {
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
    for ChemStationReaderType<C, D>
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
    RandomAccessSpectrumIterator<C, D, MultiLayerSpectrum<C, D>> for ChemStationReaderType<C, D>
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
        match (0..self.len()).find(|i| self.time(*i) >= time) {
            Some(i) => {
                self.index = i;
                Ok(self)
            }
            None => Err(SpectrumAccessError::SpectrumNotFound),
        }
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MSDataFileMetadata for ChemStationReaderType<C, D> {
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

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> ChromatogramSource for ChemStationReaderType<C, D> {
    fn get_chromatogram_by_id(&mut self, id: &str) -> Option<Chromatogram> {
        (id == "TIC").then(|| self.get_chromatogram_by_index(0)).flatten()
    }

    fn get_chromatogram_by_index(&mut self, index: usize) -> Option<Chromatogram> {
        match self.build_chromatogram(index) {
            Ok(c) => Some(c),
            Err(e) => {
                log::error!("Failed to read ChemStation chromatogram {index}: {e}");
                None
            }
        }
    }

    fn count_chromatograms(&self) -> usize {
        1
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MZFileReader<C, D, MultiLayerSpectrum<C, D>>
    for ChemStationReaderType<C, D>
{
    fn construct_index_from_stream(&mut self) -> u64 {
        self.len() as u64
    }

    /// The reader needs a path; a bare file handle is not supported.
    fn open_file(_source: File) -> io::Result<Self> {
        Err(io::Error::new(io::ErrorKind::Unsupported, "open ChemStation data by path"))
    }

    fn open_path<P>(path: P) -> io::Result<Self>
    where
        P: Into<PathBuf> + Clone,
    {
        Self::new(path.into())
    }
}
