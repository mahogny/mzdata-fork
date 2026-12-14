//! Reader for Shimadzu LabSolutions `.lcd` files.
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read};
use std::marker::PhantomData;
use std::path::{Path, PathBuf};

use mzpeaks::{peak_set::PeakSetVec, CentroidPeak, DeconvolutedPeak, MZ};

use crate::io::{traits::ChromatogramSource, DetailLevel, OffsetIndex};
use crate::meta::{
    DataProcessing, DissociationMethodTerm, FileDescription, InstrumentConfiguration, MassSpectrometryRun, Sample,
    Software, SourceFile,
};
use crate::params::{ControlledVocabulary, Unit};
use crate::prelude::*;
use crate::spectrum::{
    ArrayType, BinaryArrayMap, BinaryDataArrayType, Chromatogram, ChromatogramDescription, ChromatogramType,
    DataArray, IsolationWindow, IsolationWindowState, MultiLayerSpectrum, Precursor, Product, ScanPolarity,
    ScanWindow, SelectedIon, SignalContinuity,
};
use crate::Param;

use super::lcd::{invalid, LcdFile, QtofData, TlmData, QTOF_CENTROID_INDEX, TLM_RAW_DATA};

const CFB_MAGIC: [u8; 8] = [0xd0, 0xcf, 0x11, 0xe0, 0xa1, 0xb1, 0x1a, 0xe1];

/// Whether `path` is a Shimadzu `.lcd` file holding mass spectrometry data
/// this reader understands.
pub fn is_shimadzu_lcd<P: AsRef<Path>>(path: P) -> bool {
    let path = path.as_ref();
    if !path.is_file() {
        return false;
    }
    let mut magic = [0u8; 8];
    let ok = File::open(path).and_then(|mut f| f.read_exact(&mut magic)).is_ok();
    if !ok || magic != CFB_MAGIC {
        return false;
    }
    LcdFile::open(path).is_ok_and(|f| f.has_stream(QTOF_CENTROID_INDEX) || f.has_stream(TLM_RAW_DATA))
}

/// A chromatogram: the total ion current, or one MRM transition of an event.
#[derive(Debug, Clone, Copy)]
enum ChromEntry {
    Tic,
    Srm { event: usize, channel: usize },
}

/// A Shimadzu LabSolutions `.lcd` reader.
///
/// Q-TOF scans are spectra, by default in profile mode when the file holds
/// profile data; set [`ShimadzuReaderType::centroided`] to read the
/// instrument's centroids instead. Triple quadrupole MRM data are
/// chromatograms.
pub struct ShimadzuReaderType<C: CentroidLike + From<CentroidPeak> = CentroidPeak, D: DeconvolutedCentroidLike = DeconvolutedPeak> {
    pub detail_level: DetailLevel,
    /// Report the stored centroids even where profile data exist.
    pub centroided: bool,
    path: PathBuf,
    lcd: LcdFile,
    qtof: Option<QtofData>,
    tlm: Option<TlmData>,
    chromatograms: Vec<ChromEntry>,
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

/// [`ShimadzuReaderType`] with the default peak types.
pub type ShimadzuReader = ShimadzuReaderType<CentroidPeak, DeconvolutedPeak>;

/// A number as C++ streams print it by default (6 significant digits, no
/// trailing zeros), which is how ProteoWizard writes SRM ids.
fn g6(v: f32) -> String {
    let r: f64 = format!("{:.5e}", v as f64).parse().unwrap_or(v as f64);
    format!("{r}")
}

fn native_id(index: usize) -> String {
    format!("scan={}", index + 1)
}

fn array(kind: &ArrayType, unit: Unit, values: &[f64]) -> io::Result<DataArray> {
    let mut a = DataArray::from_name_type_size(
        kind,
        BinaryDataArrayType::Float64,
        values.len() * BinaryDataArrayType::Float64.size_of(),
    );
    a.unit = unit;
    a.extend(values).map_err(|e| invalid(e.to_string()))?;
    Ok(a)
}

fn intensity_array(values: &[f32]) -> io::Result<DataArray> {
    let mut a = DataArray::from_name_type_size(
        &ArrayType::IntensityArray,
        BinaryDataArrayType::Float32,
        values.len() * BinaryDataArrayType::Float32.size_of(),
    );
    a.unit = Unit::DetectorCounts;
    a.extend(values).map_err(|e| invalid(e.to_string()))?;
    Ok(a)
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> ShimadzuReaderType<C, D> {
    pub fn new<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let path = path.as_ref().to_path_buf();
        let mut lcd = LcdFile::open(&path)?;
        let qtof = if lcd.has_stream(QTOF_CENTROID_INDEX) { Some(QtofData::read(&mut lcd)?) } else { None };
        let tlm = if lcd.has_stream(TLM_RAW_DATA) { Some(TlmData::read(&mut lcd)?) } else { None };
        if qtof.is_none() && tlm.is_none() {
            return Err(invalid(format!("{}: no Q-TOF or triple quadrupole data", path.display())));
        }

        let mut spectrum_index = OffsetIndex::new("spectrum".to_string());
        let mut contents: Vec<Param> = Vec::new();
        let mut chromatograms = vec![ChromEntry::Tic];
        if let Some(q) = &qtof {
            for i in 0..q.len() {
                spectrum_index.insert(native_id(i), i as u64);
            }
            if q.events.iter().any(|e| e.ms_level == 1) {
                contents.push(ControlledVocabulary::MS.const_param_ident("MS1 spectrum", 1000579).into());
            }
            if q.events.iter().any(|e| e.ms_level > 1) {
                contents.push(ControlledVocabulary::MS.const_param_ident("MSn spectrum", 1000580).into());
            }
        }
        if let Some(t) = &tlm {
            if t.skipped_records > 0 {
                log::warn!(
                    "{}: {} triple quadrupole scan records are not MRM records and are not supported; skipped",
                    path.display(),
                    t.skipped_records
                );
            }
            for (e, ev) in t.events.iter().enumerate() {
                for c in 0..ev.channels.len() {
                    chromatograms.push(ChromEntry::Srm { event: e, channel: c });
                }
            }
            if !t.events.is_empty() {
                contents.push(
                    ControlledVocabulary::MS
                        .const_param_ident("selected reaction monitoring chromatogram", 1001473)
                        .into(),
                );
            }
        }

        let name = path.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
        let parent = path.canonicalize()?.parent().map(|p| p.display().to_string()).unwrap_or_default();
        let mut sf = SourceFile {
            id: name.clone(),
            name,
            location: format!("file://{parent}"),
            file_format: Some(ControlledVocabulary::MS.const_param_ident("Shimadzu Biotech LCD format", 1003009).into()),
            id_format: Some(
                ControlledVocabulary::MS.const_param_ident("Shimadzu Biotech QTOF nativeID format", 1002898).into(),
            ),
            ..Default::default()
        };
        sf.add_param(ControlledVocabulary::MS.param_val(1000569, "SHA-1", crate::io::utils::checksum_file(&path)?));
        let file_description = FileDescription::new(contents, vec![sf]);

        let mut ic = InstrumentConfiguration { id: 0, ..Default::default() };
        ic.add_param(ControlledVocabulary::MS.const_param_ident("Shimadzu instrument model", 1000124).into());
        ic.software_reference = "LabSolutions".to_string();
        let sw = Software::new(
            "LabSolutions".to_string(),
            String::new(),
            vec![ControlledVocabulary::MS.const_param_ident("Shimadzu Corporation software", 1001557).into()],
        );
        let ms_run = MassSpectrometryRun {
            id: path.file_stem().map(|s| s.to_string_lossy().to_string()),
            default_instrument_id: Some(0),
            ..Default::default()
        };
        Ok(Self {
            detail_level: DetailLevel::Full,
            centroided: false,
            path,
            lcd,
            qtof,
            tlm,
            chromatograms,
            index: 0,
            spectrum_index,
            file_description,
            instrument_configurations: HashMap::from([(0, ic)]),
            softwares: vec![sw],
            samples: Vec::new(),
            data_processings: Vec::new(),
            ms_run,
            _c: PhantomData,
            _d: PhantomData,
        })
    }

    pub fn len(&self) -> usize {
        self.qtof.as_ref().map(|q| q.len()).unwrap_or(0)
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn qtof(&self) -> Option<&QtofData> {
        self.qtof.as_ref()
    }

    pub fn tlm(&self) -> Option<&TlmData> {
        self.tlm.as_ref()
    }

    /// Retention time in minutes of the 0-based scan.
    fn scan_time(&self, index: usize) -> f64 {
        self.qtof.as_ref().and_then(|q| q.retention_ms(index)).map(|t| t as f64 / 60000.0).unwrap_or(0.0)
    }

    pub fn get_spectrum(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
        match self.read_spectrum(index) {
            Ok(s) => Some(s),
            Err(e) => {
                log::error!("Failed to read Shimadzu spectrum at index {index}: {e}");
                None
            }
        }
    }

    fn read_spectrum(&mut self, index: usize) -> io::Result<MultiLayerSpectrum<C, D>> {
        let time = self.scan_time(index);
        let q = self.qtof.as_ref().ok_or_else(|| invalid("no spectra in this file"))?;
        if index >= q.len() {
            return Err(io::Error::new(io::ErrorKind::NotFound, format!("spectrum index {index} out of range")));
        }
        let event = q.event(index)?.clone();
        let profile = !self.centroided && q.has_profile(index);

        let mut spec = MultiLayerSpectrum::<C, D>::default();
        let desc = &mut spec.description;
        desc.index = index;
        desc.id = native_id(index);
        desc.ms_level = event.ms_level;
        desc.polarity = if event.positive { ScanPolarity::Positive } else { ScanPolarity::Negative };
        desc.signal_continuity = if profile { SignalContinuity::Profile } else { SignalContinuity::Centroid };
        let kind: Param = if event.ms_level == 1 {
            ControlledVocabulary::MS.const_param_ident("MS1 spectrum", 1000579).into()
        } else {
            ControlledVocabulary::MS.const_param_ident("MSn spectrum", 1000580).into()
        };
        desc.add_param(kind);
        let scan = desc.acquisition.first_scan_mut().unwrap();
        scan.start_time = time;
        scan.instrument_configuration_id = 0;
        scan.scan_windows.push(ScanWindow::new(event.scan_low as f32, event.scan_high as f32));
        if event.ms_level > 1 {
            let mut prec = Precursor::default();
            if let Some(p) = q.precursor(index) {
                prec.add_ion(SelectedIon { mz: p.mz, intensity: p.intensity as f32, ..Default::default() });
                prec.isolation_window.target = p.mz as f32;
                prec.isolation_window.lower_bound = p.mz as f32;
                prec.isolation_window.upper_bound = p.mz as f32;
                prec.isolation_window.flags = IsolationWindowState::Complete;
            }
            // the most recent scan of a lower level
            prec.precursor_id = (0..index)
                .rev()
                .find(|i| q.event(*i).is_ok_and(|e| e.ms_level < event.ms_level))
                .map(native_id);
            prec.activation.methods_mut().push(DissociationMethodTerm::CollisionInducedDissociation);
            desc.precursor.push(prec);
        }

        if !matches!(self.detail_level, DetailLevel::MetadataOnly) {
            let q = self.qtof.as_ref().unwrap();
            let data = if profile { q.read_profile(&mut self.lcd, index)? } else { None };
            match data {
                Some((mz, intensity)) => {
                    let mut arrays = BinaryArrayMap::default();
                    arrays.add(array(&ArrayType::MZArray, Unit::MZ, &mz)?);
                    arrays.add(intensity_array(&intensity)?);
                    spec.arrays = Some(arrays);
                }
                None => {
                    spec.description.signal_continuity = SignalContinuity::Centroid;
                    let (mz, intensity) = q.read_centroids(&mut self.lcd, index)?;
                    let peaks: Vec<C> = mz
                        .iter()
                        .zip(intensity.iter())
                        .map(|(m, i)| C::from(CentroidPeak::new(*m, *i, 0)))
                        .collect();
                    spec.peaks = Some(PeakSetVec::<C, MZ>::from(peaks));
                }
            }
            spec.update_summaries();
        }
        Ok(spec)
    }

    fn chromatogram_id(&self, entry: &ChromEntry) -> String {
        match entry {
            ChromEntry::Tic => "TIC".to_string(),
            ChromEntry::Srm { event, channel } => {
                let ev = &self.tlm.as_ref().unwrap().events[*event];
                let c = &ev.channels[*channel];
                let mut id = format!(
                    "SRM SIC Q1={} Q3={} Channel={} Event={} Segment={}",
                    g6(c.q1 as f32 / 100.0),
                    g6(c.q3 as f32 / 100.0),
                    channel + 1,
                    ev.number,
                    ev.segment
                );
                if let Some(ce) = c.collision_energy {
                    id.push_str(&format!(" CE={}", g6(ce as f32)));
                }
                id
            }
        }
    }

    fn build_chromatogram(&mut self, index: usize) -> io::Result<Chromatogram> {
        let entry = *self.chromatograms.get(index).ok_or_else(|| invalid("chromatogram index out of range"))?;
        let id = self.chromatogram_id(&entry);
        let mut desc = ChromatogramDescription { id, index, ms_level: None, ..Default::default() };
        let mut arrays = BinaryArrayMap::default();
        match entry {
            ChromEntry::Tic => {
                desc.chromatogram_type = ChromatogramType::TotalIonCurrentChromatogram;
                let (times, ints, unit): (Vec<f64>, Vec<f32>, Unit) = if let Some(t) = &self.tlm {
                    (
                        t.tic.iter().map(|(t, _)| *t as f64 / 1000.0).collect(),
                        t.tic.iter().map(|(_, i)| *i as f32).collect(),
                        Unit::Second,
                    )
                } else {
                    let n = self.len();
                    let mut times = Vec::with_capacity(n);
                    let mut ints = Vec::with_capacity(n);
                    for i in 0..n {
                        times.push(self.scan_time(i));
                        let q = self.qtof.as_ref().unwrap();
                        let (_, it) = q.read_centroids(&mut self.lcd, i)?;
                        ints.push(it.iter().map(|x| *x as f64).sum::<f64>() as f32);
                    }
                    (times, ints, Unit::Minute)
                };
                arrays.add(array(&ArrayType::TimeArray, unit, &times)?);
                arrays.add(intensity_array(&ints)?);
            }
            ChromEntry::Srm { event, channel } => {
                desc.chromatogram_type = ChromatogramType::SelectedReactionMonitoringChromatogram;
                let ev = &self.tlm.as_ref().unwrap().events[event];
                let c = &ev.channels[channel];
                let (q1, q3) = (c.q1 as f32 / 100.0, c.q3 as f32 / 100.0);
                let mut prec = Precursor {
                    isolation_window: IsolationWindow::new(q1, q1, q1, IsolationWindowState::Complete),
                    ..Default::default()
                };
                prec.add_ion(SelectedIon { mz: q1 as f64, ..Default::default() });
                prec.activation.methods_mut().push(DissociationMethodTerm::CollisionInducedDissociation);
                if let Some(ce) = c.collision_energy {
                    prec.activation.energy = ce as f32;
                }
                desc.precursor.push(prec);
                desc.products.push(Product::new(IsolationWindow::new(q3, q3, q3, IsolationWindowState::Complete)));
                let times: Vec<f64> = ev.times_ms.iter().map(|t| *t as f64 / 1000.0).collect();
                let ints: Vec<f32> = ev.intensities[channel].iter().map(|v| *v as f32).collect();
                arrays.add(array(&ArrayType::TimeArray, Unit::Second, &times)?);
                arrays.add(intensity_array(&ints)?);
            }
        }
        Ok(Chromatogram::new(desc, arrays))
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> Iterator for ShimadzuReaderType<C, D> {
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
    for ShimadzuReaderType<C, D>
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
    RandomAccessSpectrumIterator<C, D, MultiLayerSpectrum<C, D>> for ShimadzuReaderType<C, D>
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

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MSDataFileMetadata for ShimadzuReaderType<C, D> {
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

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> ChromatogramSource for ShimadzuReaderType<C, D> {
    fn get_chromatogram_by_id(&mut self, id: &str) -> Option<Chromatogram> {
        let i = self.chromatograms.iter().position(|e| self.chromatogram_id(e) == id)?;
        self.get_chromatogram_by_index(i)
    }

    fn get_chromatogram_by_index(&mut self, index: usize) -> Option<Chromatogram> {
        match self.build_chromatogram(index) {
            Ok(c) => Some(c),
            Err(e) => {
                log::error!("Failed to read Shimadzu chromatogram {index}: {e}");
                None
            }
        }
    }

    fn count_chromatograms(&self) -> usize {
        self.chromatograms.len()
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MZFileReader<C, D, MultiLayerSpectrum<C, D>>
    for ShimadzuReaderType<C, D>
{
    fn construct_index_from_stream(&mut self) -> u64 {
        self.len() as u64
    }

    /// The reader needs a path; a bare file handle is not supported.
    fn open_file(_source: File) -> io::Result<Self> {
        Err(io::Error::new(io::ErrorKind::Unsupported, "open Shimadzu .lcd files by path"))
    }

    fn open_path<P>(path: P) -> io::Result<Self>
    where
        P: Into<PathBuf> + Clone,
    {
        Self::new(path.into())
    }
}

#[cfg(test)]
mod test {
    use super::g6;

    #[test]
    fn test_g6() {
        assert_eq!(g6(1059.0), "1059");
        assert_eq!(g6(244.15), "244.15");
        assert_eq!(g6(50.647), "50.647");
    }
}
