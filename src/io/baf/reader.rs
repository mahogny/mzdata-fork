//! Reader for Bruker BAF `.d` directories (`analysis.baf`).
use std::cell::RefCell;
use std::collections::HashMap;
use std::fs::File;
use std::io;
use std::marker::PhantomData;
use std::path::{Path, PathBuf};
use std::sync::Once;

use mzpeaks::{peak_set::PeakSetVec, CentroidPeak, DeconvolutedPeak, MZ};

use crate::io::{traits::ChromatogramSource, DetailLevel, OffsetIndex};
use crate::meta::{
    DataProcessing, FileDescription, InstrumentConfiguration, MassSpectrometryRun, Sample, Software, SourceFile,
};
use crate::params::{ControlledVocabulary, Unit};
use crate::prelude::*;
use crate::spectrum::{
    ArrayType, BinaryArrayMap, BinaryDataArrayType, Chromatogram, ChromatogramDescription, ChromatogramType,
    DataArray, IsolationWindowState, MultiLayerSpectrum, Precursor, ScanPolarity, ScanWindow, SelectedIon,
    SignalContinuity,
};
use crate::Param;

use super::file::{baf_path, invalid, sniff, BafFile, BafOptions};

/// Whether `path` is a Bruker BAF file or a `.d` directory holding one.
pub fn is_baf<P: AsRef<Path>>(path: P) -> bool {
    baf_path(path.as_ref()).is_some_and(|p| p.is_file() && sniff(&p))
}

fn native_id(id: u32) -> String {
    format!("scan={id}")
}

static COMPRESSED_PROFILE: Once = Once::new();

/// A Bruker BAF reader.
///
/// Spectra are numbered by their id in the file (`scan=N`). A spectrum is
/// read as profile when it has a profile spectrum this reader can decode and
/// [`centroided`](Self::centroided) is false, else as its line (centroid)
/// spectrum.
pub struct BafReaderType<C: CentroidLike + From<CentroidPeak> = CentroidPeak, D: DeconvolutedCentroidLike = DeconvolutedPeak> {
    pub detail_level: DetailLevel,
    /// Read line spectra even where profile spectra are available.
    pub centroided: bool,
    path: PathBuf,
    file: RefCell<BafFile>,
    /// The spectrum each MS/MS spectrum came from: the last earlier one
    /// without precursors.
    parents: Vec<Option<u32>>,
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

/// [`BafReaderType`] with the default peak types.
pub type BafReader = BafReaderType<CentroidPeak, DeconvolutedPeak>;

fn ms(name: &'static str, acc: u32) -> Param {
    ControlledVocabulary::MS.const_param_ident(name, acc).into()
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> BafReaderType<C, D> {
    /// Open with the default [`BafOptions`] (recalibration applied).
    pub fn new<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        Self::with_options(path, &BafOptions::default())
    }

    pub fn with_options<P: AsRef<Path>>(path: P, options: &BafOptions) -> io::Result<Self> {
        let file = BafFile::open_with(path.as_ref(), options)?;
        let mut spectrum_index = OffsetIndex::new("spectrum".to_string());
        let mut parents = Vec::with_capacity(file.len());
        let mut last_ms1 = None;
        for (i, s) in file.spectra.iter().enumerate() {
            spectrum_index.insert(native_id(s.id), i as u64);
            if s.precursors.is_empty() {
                parents.push(None);
                last_ms1 = Some(s.id);
            } else {
                parents.push(last_ms1);
            }
        }
        let mut contents = Vec::new();
        if file.spectra.iter().any(|s| s.precursors.is_empty()) {
            contents.push(ms("MS1 spectrum", 1000579));
        }
        if file.spectra.iter().any(|s| !s.precursors.is_empty()) {
            contents.push(ms("MSn spectrum", 1000580));
        }
        let dir = file.path.canonicalize()?.parent().map(|p| p.display().to_string()).unwrap_or_default();
        let name = file.path.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
        let mut sf = SourceFile {
            id: name.clone(),
            name,
            location: format!("file://{dir}"),
            file_format: Some(ms("Bruker BAF format", 1000815)),
            id_format: Some(ms("Bruker BAF nativeID format", 1000772)),
            ..Default::default()
        };
        sf.add_param(ControlledVocabulary::MS.param_val(1000569, "SHA-1", crate::io::utils::checksum_file(&file.path)?));
        let file_description = FileDescription::new(contents, vec![sf]);

        let info = &file.info;
        let mut ic = InstrumentConfiguration { id: 0, ..Default::default() };
        ic.add_param(ms("Bruker Daltonics instrument model", 1000122));
        if !info.instrument.is_empty() {
            ic.add_param(Param::new_key_value("instrument model name", info.instrument.clone()));
        }
        ic.software_reference = "ACQ_SW".to_string();
        let mut sw = Software::new("ACQ_SW".to_string(), info.software_version.clone(), Vec::new());
        sw.add_param(Param::new_key_value(
            "software name",
            if info.software.is_empty() { "unknown".to_string() } else { info.software.clone() },
        ));
        let dpath = file.path.parent().unwrap_or(Path::new(""));
        let ms_run = MassSpectrometryRun {
            id: dpath.file_stem().map(|s| s.to_string_lossy().to_string()),
            default_instrument_id: Some(0),
            start_time: info.acquired.map(|(t, _)| t),
            ..Default::default()
        };
        let samples = if info.sample_name.is_empty() {
            Vec::new()
        } else {
            vec![Sample::new(info.sample_name.clone(), Some(info.sample_name.clone()), Vec::new())]
        };
        Ok(Self {
            detail_level: DetailLevel::Full,
            centroided: false,
            path: path.as_ref().to_path_buf(),
            file: RefCell::new(file),
            parents,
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
        self.file.borrow().len()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The parsed file.
    pub fn baf(&self) -> std::cell::Ref<'_, BafFile> {
        self.file.borrow()
    }

    fn time(&self, index: usize) -> f64 {
        self.file.borrow().spectra[index].time_ms as f64 / 60000.0
    }

    pub fn get_spectrum(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
        match self.read_spectrum(index) {
            Ok(s) => Some(s),
            Err(e) => {
                log::error!("Failed to read BAF spectrum at index {index}: {e}");
                None
            }
        }
    }

    fn read_spectrum(&self, index: usize) -> io::Result<MultiLayerSpectrum<C, D>> {
        let mut file = self.file.borrow_mut();
        let rec = file
            .spectra
            .get(index)
            .cloned()
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, format!("spectrum index {index} out of range")))?;
        let var = |name: &str| file.variable(&rec, name).map(|v| v.as_f64());
        let mut spec = MultiLayerSpectrum::<C, D>::default();
        let desc = &mut spec.description;
        desc.index = index;
        desc.id = native_id(rec.id);
        desc.ms_level = rec.ms_level();
        desc.polarity = match rec.key.polarity() {
            0 => ScanPolarity::Positive,
            1 => ScanPolarity::Negative,
            _ => ScanPolarity::Unknown,
        };
        desc.add_param(if rec.precursors.is_empty() { ms("MS1 spectrum", 1000579) } else { ms("MSn spectrum", 1000580) });
        let scan = desc.acquisition.first_scan_mut().unwrap();
        scan.start_time = rec.time_ms as f64 / 60000.0;
        scan.instrument_configuration_id = 0;
        let lo = var("Mode_ScanBegin").or_else(|| var("MW_low"));
        let hi = var("Mode_ScanEnd").or_else(|| var("MW_high"));
        if let (Some(lo), Some(hi)) = (lo, hi) {
            scan.scan_windows.push(ScanWindow::new(lo as f32, hi as f32));
        }
        if let Some(&mz) = rec.precursors.last() {
            let mut prec = Precursor::default();
            let charge = var("MSMS_PreCursorChargeState").map(|c| c as i32).filter(|c| *c != 0);
            prec.add_ion(SelectedIon { mz: mz as f64, charge, ..Default::default() });
            if let Some(target) = var("MSMS_IsolationMass_Act") {
                let w = &mut prec.isolation_window;
                w.target = target as f32;
                if let Some(width) = var("Quadrupole_IsolationResolution_Act") {
                    w.lower_bound = (target - width / 2.0) as f32;
                    w.upper_bound = (target + width / 2.0) as f32;
                    w.flags = IsolationWindowState::Complete;
                }
                *w.unit_mut() = Unit::MZ;
            }
            if let Some(ce) = var("Collision_Energy_Act") {
                prec.activation.energy = ce as f32;
            }
            prec.precursor_id = self.parents[index].map(native_id);
            desc.precursor.push(prec);
        }

        let use_profile = !self.centroided && rec.profile.is_some() && {
            let ok = file.profile_readable(index)?;
            if !ok {
                COMPRESSED_PROFILE.call_once(|| {
                    log::warn!("BAF: compressed profile spectra are not supported; reading line spectra instead")
                });
            }
            ok
        };
        let summary = file.line_summary(index)?;
        if !matches!(self.detail_level, DetailLevel::MetadataOnly) {
            if use_profile {
                let (mz, intensity) = file.profile_spectrum(index)?.unwrap();
                spec.description.signal_continuity = SignalContinuity::Profile;
                let mut arrays = BinaryArrayMap::default();
                let mut mz_array = DataArray::from_name_type_size(
                    &ArrayType::MZArray,
                    BinaryDataArrayType::Float64,
                    mz.len() * BinaryDataArrayType::Float64.size_of(),
                );
                mz_array.unit = Unit::MZ;
                mz_array.extend(&mz).map_err(|e| invalid(e.to_string()))?;
                arrays.add(mz_array);
                let mut int_array = DataArray::from_name_type_size(
                    &ArrayType::IntensityArray,
                    BinaryDataArrayType::Float32,
                    intensity.len() * BinaryDataArrayType::Float32.size_of(),
                );
                int_array.unit = Unit::DetectorCounts;
                int_array.extend(&intensity).map_err(|e| invalid(e.to_string()))?;
                arrays.add(int_array);
                spec.arrays = Some(arrays);
            } else {
                spec.description.signal_continuity = SignalContinuity::Centroid;
                let (mz, intensity) = file.line_spectrum(index)?.unwrap_or_default();
                let peaks: Vec<C> =
                    mz.iter().zip(intensity.iter()).map(|(m, i)| C::from(CentroidPeak::new(*m, *i, 0))).collect();
                spec.peaks = Some(PeakSetVec::<C, MZ>::from(peaks));
            }
            spec.update_summaries();
            // the total ion current the instrument recorded: the sum of the
            // line intensities, also for profile spectra
            if let Some(s) = summary {
                if let Some(p) = spec.description.params_mut().iter_mut().find(|p| p.accession == Some(1000285)) {
                    p.value = (s.sum_intensity as f64).into();
                }
            }
        } else {
            spec.description.signal_continuity =
                if use_profile { SignalContinuity::Profile } else { SignalContinuity::Centroid };
        }
        Ok(spec)
    }

    fn build_chromatogram(&self, index: usize) -> io::Result<Chromatogram> {
        if index != 0 {
            return Err(invalid("chromatogram index out of range"));
        }
        let n = self.len();
        let times: Vec<f64> = (0..n).map(|i| self.time(i)).collect();
        let mut ints = Vec::with_capacity(n);
        let mut file = self.file.borrow_mut();
        for i in 0..n {
            ints.push(file.line_summary(i)?.map(|s| s.sum_intensity).unwrap_or(0.0));
        }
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

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> Iterator for BafReaderType<C, D> {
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
    for BafReaderType<C, D>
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
    RandomAccessSpectrumIterator<C, D, MultiLayerSpectrum<C, D>> for BafReaderType<C, D>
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

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MSDataFileMetadata for BafReaderType<C, D> {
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

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> ChromatogramSource for BafReaderType<C, D> {
    fn get_chromatogram_by_id(&mut self, id: &str) -> Option<Chromatogram> {
        (id == "TIC").then(|| self.get_chromatogram_by_index(0)).flatten()
    }

    fn get_chromatogram_by_index(&mut self, index: usize) -> Option<Chromatogram> {
        match self.build_chromatogram(index) {
            Ok(c) => Some(c),
            Err(e) => {
                log::error!("Failed to read BAF chromatogram {index}: {e}");
                None
            }
        }
    }

    fn count_chromatograms(&self) -> usize {
        1
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MZFileReader<C, D, MultiLayerSpectrum<C, D>>
    for BafReaderType<C, D>
{
    fn construct_index_from_stream(&mut self) -> u64 {
        self.len() as u64
    }

    /// The reader needs a path; a bare file handle is not supported.
    fn open_file(_source: File) -> io::Result<Self> {
        Err(io::Error::new(io::ErrorKind::Unsupported, "open BAF data by path"))
    }

    fn open_path<P>(path: P) -> io::Result<Self>
    where
        P: Into<PathBuf> + Clone,
    {
        Self::new(path.into())
    }
}
