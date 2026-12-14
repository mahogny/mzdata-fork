//! Reader for Waters MassLynx `.raw` directories.
use std::collections::HashMap;
use std::fs::File;
use std::io;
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
    DataArray, IsolationWindowState, MultiLayerSpectrum, Precursor, ScanPolarity, ScanWindow, SelectedIon,
    SignalContinuity,
};
use crate::Param;

use super::raw::{find_ci, function_type, SpectrumKind, WatersRaw};

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Whether `path` is a Waters MassLynx `.raw` directory.
pub fn is_waters_raw<P: AsRef<Path>>(path: P) -> bool {
    let path = path.as_ref();
    path.is_dir() && find_ci(path, "_FUNCTNS.INF").is_some()
}

/// A spectrum: function position and 0-based scan.
#[derive(Debug, Clone, Copy)]
struct Entry {
    function: usize,
    scan: usize,
}

/// A chromatogram: TIC, or an MRM transition.
#[derive(Debug, Clone)]
enum ChromEntry {
    Tic,
    Srm { function: usize, offset: usize, q1: f32, q3: f32, negative: bool },
    Analog(usize),
}

/// A Waters MassLynx `.raw` reader.
pub struct WatersReaderType<C: CentroidLike + From<CentroidPeak> = CentroidPeak, D: DeconvolutedCentroidLike = DeconvolutedPeak> {
    pub detail_level: DetailLevel,
    raw: WatersRaw,
    entries: Vec<Entry>,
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

/// [`WatersReaderType`] with the default peak types.
pub type WatersReader = WatersReaderType<CentroidPeak, DeconvolutedPeak>;

/// A number as C++ streams print it by default (6 significant digits, no
/// trailing zeros), which is how ProteoWizard writes SRM ids.
fn g6(v: f32) -> String {
    let r: f64 = format!("{:.5e}", v as f64).parse().unwrap_or(v as f64);
    format!("{r}")
}

fn native_id(function: usize, scan: usize) -> String {
    format!("function={function} process=0 scan={}", scan + 1)
}

/// The id of a spectrum: ion mobility functions are read summed over drift
/// time, and are given ids of the form ProteoWizard uses for spectra
/// combined over drift time, as its `scan=` ids number drift bins there.
fn spectrum_id(raw: &WatersRaw, e: &Entry, index: usize) -> String {
    let f = &raw.functions[e.function];
    if f.ion_mobility {
        format!("merged={} function={} block={}", index + 1, f.info.number, e.scan + 1)
    } else {
        native_id(f.info.number, e.scan)
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> WatersReaderType<C, D> {
    pub fn new<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let raw = WatersRaw::open(path)?;
        let mut entries = Vec::new();
        let mut chromatograms = vec![ChromEntry::Tic];
        for (fi, f) in raw.functions.iter().enumerate() {
            let Some((_, kind)) = f.info.ms_kind() else { continue };
            if kind == SpectrumKind::Srm {
                if f.width != 4 {
                    log::warn!(
                        "{}: MRM function {} stores {} byte values, which are not supported; skipped",
                        raw.path.display(),
                        f.info.number,
                        f.width
                    );
                    continue;
                }
                let n = f.scans.first().map(|s| s.count.unwrap_or(((s.end - s.offset) / 4) as u32)).unwrap_or(0) as usize;
                for k in 0..n.min(f.info.low.len()) {
                    chromatograms.push(ChromEntry::Srm {
                        function: fi,
                        offset: k,
                        q1: f.info.low[k],
                        q3: f.info.high[k],
                        negative: f.info.negative,
                    });
                }
                continue;
            }
            if !matches!(f.width, 6 | 8 | 12) {
                log::warn!(
                    "{}: function {} stores {} byte records, which are not supported; skipped",
                    raw.path.display(),
                    f.info.number,
                    f.width
                );
                continue;
            }
            for s in 0..f.scans.len() {
                entries.push(Entry { function: fi, scan: s });
            }
        }
        for k in 0..raw.analog.len() {
            chromatograms.push(ChromEntry::Analog(k));
        }
        // spectra are ordered by retention time across functions
        entries.sort_by(|a, b| {
            let (ta, tb) = (raw.functions[a.function].scans[a.scan].time, raw.functions[b.function].scans[b.scan].time);
            ta.total_cmp(&tb).then(a.function.cmp(&b.function)).then(a.scan.cmp(&b.scan))
        });
        let mut spectrum_index = OffsetIndex::new("spectrum".to_string());
        for (i, e) in entries.iter().enumerate() {
            spectrum_index.insert(spectrum_id(&raw, e, i), i as u64);
        }
        let mut source_files = Vec::new();
        for name in ["_FUNCTNS.INF", "_HEADER.TXT"] {
            let Some(p) = find_ci(&raw.path, name) else { continue };
            let mut sf = SourceFile {
                id: name.to_string(),
                name: name.to_string(),
                location: format!("file://{}", raw.path.canonicalize()?.display()),
                file_format: Some(ControlledVocabulary::MS.const_param_ident("Waters raw format", 1000526).into()),
                id_format: Some(ControlledVocabulary::MS.const_param_ident("Waters nativeID format", 1000769).into()),
                ..Default::default()
            };
            sf.add_param(ControlledVocabulary::MS.param_val(1000569, "SHA-1", crate::io::utils::checksum_file(&p)?));
            source_files.push(sf);
        }
        let mut contents: Vec<Param> = Vec::new();
        let kinds: Vec<(u8, SpectrumKind)> = raw.functions.iter().filter_map(|f| f.info.ms_kind()).collect();
        // an MSe high energy function: see `read_spectrum`
        let mse = raw.functions.get(1).is_some_and(|f| {
            f.info.ms_kind() == Some((1, SpectrumKind::MS1))
                && !f.info.lock_mass
                && f.stats.get(0, "Collision Energy").is_some_and(|c| c.abs() > 0.0)
        });
        if kinds.iter().any(|(l, k)| *l == 1 && *k != SpectrumKind::Srm) {
            contents.push(ControlledVocabulary::MS.const_param_ident("MS1 spectrum", 1000579).into());
        }
        if mse || kinds.iter().any(|(l, k)| *l > 1 && *k != SpectrumKind::Srm) {
            contents.push(ControlledVocabulary::MS.const_param_ident("MSn spectrum", 1000580).into());
        }
        if kinds.iter().any(|(_, k)| *k == SpectrumKind::Srm) {
            contents.push(
                ControlledVocabulary::MS.const_param_ident("selected reaction monitoring chromatogram", 1001473).into(),
            );
        }
        let file_description = FileDescription::new(contents, source_files);
        let mut ic = InstrumentConfiguration { id: 0, ..Default::default() };
        if let Some(model) = raw.header.get("Instrument") {
            ic.add_param(Param::new_key_value("instrument model name", model.clone()));
        }
        let version = raw.header.get("Version").cloned().unwrap_or_default();
        let sw = Software::new(
            "MassLynx".to_string(),
            version,
            vec![ControlledVocabulary::MS.const_param_ident("MassLynx", 1000534).into()],
        );
        ic.software_reference = "MassLynx".to_string();
        let ms_run = MassSpectrometryRun {
            id: raw.path.file_stem().map(|s| s.to_string_lossy().to_string()),
            default_instrument_id: Some(0),
            ..Default::default()
        };
        let samples = raw
            .header
            .get("Sample Description")
            .filter(|s| !s.is_empty())
            .map(|s| vec![Sample::new(s.clone(), Some(s.clone()), Vec::new())])
            .unwrap_or_default();
        Ok(Self {
            detail_level: DetailLevel::Full,
            raw,
            entries,
            chromatograms,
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

    pub fn waters(&self) -> &WatersRaw {
        &self.raw
    }

    pub fn waters_mut(&mut self) -> &mut WatersRaw {
        &mut self.raw
    }

    pub fn get_spectrum(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
        match self.read_spectrum(index) {
            Ok(s) => Some(s),
            Err(e) => {
                log::error!("Failed to read Waters spectrum at index {index}: {e}");
                None
            }
        }
    }

    fn read_spectrum(&mut self, index: usize) -> io::Result<MultiLayerSpectrum<C, D>> {
        let e = *self
            .entries
            .get(index)
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, format!("spectrum index {index} out of range")))?;
        let f = &self.raw.functions[e.function];
        let info = f.info.clone();
        let (mut ms_level, mut kind) = info.ms_kind().ok_or_else(|| invalid("not an MS function"))?;
        let stat_ce = f.stats.get(e.scan, "Collision Energy");
        // MSe: a second function recording MS1 type scans with a collision
        // energy is the high energy function (as ProteoWizard reports it).
        if ms_level == 1
            && kind == SpectrumKind::MS1
            && info.number == 2
            && !info.lock_mass
            && stat_ce.map(|c| c.abs() > 0.0).unwrap_or(false)
        {
            ms_level = 2;
            kind = SpectrumKind::MSn;
        }
        let profile = f.is_profile(e.scan);
        let time = f.scans[e.scan].time as f64;
        let (lo, hi) = (info.low[0] as f64, info.high[0] as f64);
        let set_mass_stat = f.stats.get(e.scan, "Set Mass").unwrap_or(0.0);

        let mut spec = MultiLayerSpectrum::<C, D>::default();
        let desc = &mut spec.description;
        desc.index = index;
        desc.id = spectrum_id(&self.raw, &e, index);
        desc.ms_level = ms_level;
        desc.polarity = if info.negative { ScanPolarity::Negative } else { ScanPolarity::Positive };
        desc.signal_continuity = if profile { SignalContinuity::Profile } else { SignalContinuity::Centroid };
        let kind_param: Param = match kind {
            SpectrumKind::MS1 => ControlledVocabulary::MS.const_param_ident("MS1 spectrum", 1000579),
            SpectrumKind::MSn => ControlledVocabulary::MS.const_param_ident("MSn spectrum", 1000580),
            SpectrumKind::Sim => ControlledVocabulary::MS.const_param_ident("SIM spectrum", 1000582),
            SpectrumKind::Srm => ControlledVocabulary::MS.const_param_ident("SRM spectrum", 1000583),
            SpectrumKind::NeutralLoss => {
                ControlledVocabulary::MS.const_param_ident("constant neutral loss spectrum", 1000326)
            }
            SpectrumKind::NeutralGain => {
                ControlledVocabulary::MS.const_param_ident("constant neutral gain spectrum", 1000325)
            }
        }
        .into();
        desc.add_param(kind_param);
        if f.ion_mobility {
            desc.add_param(Param::new_key_value("ion mobility", "summed over drift time"));
        }
        let event = desc.acquisition.first_scan_mut().unwrap();
        event.start_time = time;
        event.instrument_configuration_id = 0;
        event.scan_windows.push(ScanWindow::new(lo as f32, hi as f32));
        if ms_level > 1 {
            let mut prec = Precursor::default();
            // the scan's set mass, else the function's, else the middle of
            // the scanned range
            let fn_set_mass = if info.function_type == function_type::DAUGHTERS { info.set_mass as f64 } else { 0.0 };
            let set_mass = if set_mass_stat > 0.0 { set_mass_stat } else { fn_set_mass };
            let w = &mut prec.isolation_window;
            let target = if set_mass > 0.0 {
                w.lower_bound = set_mass as f32;
                w.upper_bound = set_mass as f32;
                set_mass
            } else {
                let mid = (lo + hi) / 2.0;
                w.lower_bound = (mid - (hi - mid)) as f32;
                w.upper_bound = hi as f32;
                mid
            };
            w.target = target as f32;
            w.flags = IsolationWindowState::Complete;
            prec.add_ion(SelectedIon { mz: target, ..Default::default() });
            prec.activation
                .methods_mut()
                .push(crate::meta::DissociationMethodTerm::BeamTypeCollisionInducedDissociation);
            if let Some(ce) = stat_ce {
                if ce.abs() > 0.0 {
                    prec.activation.energy = ce.abs() as f32;
                }
            }
            desc.precursor.push(prec);
        }

        if !matches!(self.detail_level, DetailLevel::MetadataOnly) {
            let (mz, intensity) = self.raw.functions[e.function].read_scan(e.scan)?;
            if !profile {
                let peaks: Vec<C> =
                    mz.iter().zip(intensity.iter()).map(|(m, i)| C::from(CentroidPeak::new(*m, *i, 0))).collect();
                spec.peaks = Some(PeakSetVec::<C, MZ>::from(peaks));
            } else {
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
            }
            spec.update_summaries();
        }
        Ok(spec)
    }

    fn chromatogram_id(&self, entry: &ChromEntry) -> String {
        match entry {
            ChromEntry::Tic => "TIC".to_string(),
            ChromEntry::Srm { function, offset, q1, q3, negative } => {
                let sign = if *negative { "- " } else { "" };
                format!(
                    "{sign}SRM SIC Q1={} Q3={} function={} offset={offset}",
                    g6(*q1),
                    g6(*q3),
                    self.raw.functions[*function].info.number
                )
            }
            // named as ProteoWizard names them: without "%", trimmed
            ChromEntry::Analog(k) => self.raw.analog[*k].description.replace('%', "").trim().to_string(),
        }
    }

    fn build_chromatogram(&mut self, index: usize) -> io::Result<Chromatogram> {
        let entry = self.chromatograms.get(index).cloned().ok_or_else(|| invalid("chromatogram index out of range"))?;
        let id = self.chromatogram_id(&entry);
        let (ctype, times, ints) = match entry {
            ChromEntry::Tic => {
                let mut times = Vec::with_capacity(self.entries.len());
                let mut ints = Vec::with_capacity(self.entries.len());
                for i in 0..self.entries.len() {
                    let e = self.entries[i];
                    let t = self.raw.functions[e.function].scans[e.scan].time as f64;
                    let (_, it) = self.raw.functions[e.function].read_scan(e.scan)?;
                    times.push(t);
                    ints.push(it.iter().map(|x| *x as f64).sum::<f64>() as f32);
                }
                (ChromatogramType::TotalIonCurrentChromatogram, times, ints)
            }
            ChromEntry::Srm { function, offset, .. } => {
                let f = &mut self.raw.functions[function];
                let times = f.scans.iter().map(|s| s.time as f64).collect();
                let ints = f.transition_trace(offset)?;
                (ChromatogramType::SelectedReactionMonitoringChromatogram, times, ints)
            }
            ChromEntry::Analog(k) => {
                let a = &self.raw.analog[k];
                let name = id.to_ascii_lowercase();
                let unit = a.unit.trim();
                let ctype = if name.contains("temp") && unit.trim_start_matches('\u{b0}').eq_ignore_ascii_case("C") {
                    ChromatogramType::TemperatureChromatogram
                } else if name.contains("pressure") && !unit.eq_ignore_ascii_case("LSU") {
                    ChromatogramType::PressureChromatogram
                } else {
                    ChromatogramType::ElectromagneticRadiationChromatogram
                };
                (ctype, a.times.clone(), a.values.clone())
            }
        };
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
        let mut desc = ChromatogramDescription { id, index, ms_level: None, ..Default::default() };
        desc.chromatogram_type = ctype;
        Ok(Chromatogram::new(desc, arrays))
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> Iterator for WatersReaderType<C, D> {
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
    for WatersReaderType<C, D>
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
    RandomAccessSpectrumIterator<C, D, MultiLayerSpectrum<C, D>> for WatersReaderType<C, D>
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
        let pos = self
            .entries
            .iter()
            .position(|e| self.raw.functions[e.function].scans[e.scan].time as f64 >= time);
        match pos {
            Some(i) => {
                self.index = i;
                Ok(self)
            }
            None => Err(SpectrumAccessError::SpectrumNotFound),
        }
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MSDataFileMetadata for WatersReaderType<C, D> {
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
        self.raw.path.file_name().and_then(|s| s.to_str())
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> ChromatogramSource for WatersReaderType<C, D> {
    fn get_chromatogram_by_id(&mut self, id: &str) -> Option<Chromatogram> {
        let i = self.chromatograms.iter().position(|e| self.chromatogram_id(e) == id)?;
        self.get_chromatogram_by_index(i)
    }

    fn get_chromatogram_by_index(&mut self, index: usize) -> Option<Chromatogram> {
        match self.build_chromatogram(index) {
            Ok(c) => Some(c),
            Err(e) => {
                log::error!("Failed to read Waters chromatogram {index}: {e}");
                None
            }
        }
    }

    fn count_chromatograms(&self) -> usize {
        self.chromatograms.len()
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MZFileReader<C, D, MultiLayerSpectrum<C, D>>
    for WatersReaderType<C, D>
{
    fn construct_index_from_stream(&mut self) -> u64 {
        self.len() as u64
    }

    /// A Waters `.raw` dataset is a directory; it cannot be read from a
    /// single file handle.
    fn open_file(_source: File) -> io::Result<Self> {
        Err(io::Error::new(io::ErrorKind::Unsupported, "Waters .raw data is a directory; open it by path"))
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
        assert_eq!(g6(209.0193), "209.019");
        assert_eq!(g6(136.82), "136.82");
        assert_eq!(g6(224.0), "224");
        assert_eq!(g6(299.2), "299.2");
    }
}
