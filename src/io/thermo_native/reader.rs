//! An mzdata spectrum reader on top of the native Thermo RAW decoder.
//!
//! The metadata model follows the `.NET` backend in [`crate::io::thermo`]
//! (which in turn follows the `thermorawfilereader` helper library), so that
//! the two readers can be compared spectrum by spectrum.

use std::collections::HashMap;
use std::io;
use std::marker::PhantomData;
use std::path::PathBuf;
use std::sync::Arc;

use mzpeaks::{peak_set::PeakSetVec, prelude::*, CentroidPeak, DeconvolutedPeak, MZ};

use crate::io::{traits::ChromatogramSource, DetailLevel, OffsetIndex};
use crate::meta::{
    ComponentType, DataProcessing, DissociationMethodTerm, FileDescription, InstrumentConfiguration,
    IonizationTypeTerm, MassAnalyzerTerm, MassSpectrometryRun, Sample, Software, SourceFile,
    DetectorTypeTerm,
};
use crate::params::{ControlledVocabulary, Unit, Value};
use crate::prelude::*;
use crate::spectrum::{
    ArrayType, BinaryArrayMap, BinaryDataArrayType, Chromatogram, ChromatogramDescription,
    ChromatogramType, DataArray, IsolationWindowState, MultiLayerSpectrum, Precursor, ScanEvent,
    ScanPolarity, ScanWindow, SelectedIon, SignalContinuity,
};
use crate::Param;

use super::bytes::ByteSource;
use super::device::{Reaction, ScanEvent as RawScanEvent};
use super::instruments::{
    create_instrument_configurations, instrument_model_to_detector, instrument_model_to_ion_sources,
    instrument_model_to_mass_analyzers, parse_instrument_model, InstrumentModelType,
};
use super::raw::{RawFile, TrailerValue};

macro_rules! param {
    ($name:expr, $acc:expr) => {
        ControlledVocabulary::MS.const_param_ident($name, $acc)
    };
}

const SOURCE_FILE_ID: &str = "RAW1";

fn make_native_id(index: usize) -> String {
    format!("controllerType=0 controllerNumber=1 scan={}", index + 1)
}

/// Mass analyzer of a scan event (`mass_analyzer_type` field).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MassAnalyzer {
    ITMS,
    TQMS,
    SQMS,
    TOFMS,
    FTMS,
    Sector,
    ASTMS,
    Unknown,
}

impl MassAnalyzer {
    fn from_code(code: u8) -> Self {
        match code {
            0 => Self::ITMS,
            // The .NET backend does not map triple quadrupole analyzers;
            // kept identical for now so the two readers agree.
            1 => Self::Unknown,
            2 => Self::SQMS,
            3 => Self::TOFMS,
            4 => Self::FTMS,
            5 => Self::Sector,
            7 => Self::ASTMS,
            _ => Self::Unknown,
        }
    }

    fn from_term(term: &MassAnalyzerTerm) -> Self {
        match term {
            MassAnalyzerTerm::RadialEjectionLinearIonTrap => Self::ITMS,
            MassAnalyzerTerm::Orbitrap => Self::FTMS,
            MassAnalyzerTerm::AsymmetricTrackLosslessTimeOfFlightAnalyzer => Self::ASTMS,
            MassAnalyzerTerm::TimeOfFlight => Self::TOFMS,
            MassAnalyzerTerm::MagneticSector => Self::Sector,
            _ => Self::Unknown,
        }
    }

    fn term(self) -> MassAnalyzerTerm {
        match self {
            Self::ITMS => MassAnalyzerTerm::RadialEjectionLinearIonTrap,
            Self::FTMS => MassAnalyzerTerm::Orbitrap,
            Self::ASTMS => MassAnalyzerTerm::AsymmetricTrackLosslessTimeOfFlightAnalyzer,
            Self::TOFMS => MassAnalyzerTerm::TimeOfFlight,
            Self::Sector => MassAnalyzerTerm::MagneticSector,
            _ => MassAnalyzerTerm::MassAnalyzerType,
        }
    }

    fn detector(self) -> DetectorTypeTerm {
        match self {
            Self::ITMS | Self::ASTMS => DetectorTypeTerm::ElectronMultiplier,
            Self::FTMS => DetectorTypeTerm::InductiveDetector,
            _ => DetectorTypeTerm::DetectorType,
        }
    }
}

/// Ionization mode codes of a scan event (`ionization_mode` field).
mod ionization {
    pub const EI: u8 = 0;
    pub const CI: u8 = 1;
    pub const FAB: u8 = 2;
    pub const ESI: u8 = 3;
    pub const APCI: u8 = 4;
    pub const NSI: u8 = 5;
    pub const TSP: u8 = 6;
    pub const MALDI: u8 = 8;
    pub const GD: u8 = 9;
    pub const CARD_NSI: u8 = 12;
}

fn ionization_inlet(code: u8) -> Option<Param> {
    use ionization::*;
    match code {
        CARD_NSI | NSI => Some(param!("nanospray inlet", 1000485).into()),
        ESI => Some(param!("electrospray inlet", 1000057).into()),
        TSP => Some(param!("thermospray inlet", 1000069).into()),
        FAB => Some(param!("continuous flow fast atom bombardment", 1000055).into()),
        _ => None,
    }
}

fn ionization_term(code: u8) -> Param {
    use ionization::*;
    match code {
        CARD_NSI | NSI => IonizationTypeTerm::Nanoelectrospray,
        ESI => IonizationTypeTerm::ElectrosprayIonization,
        APCI => IonizationTypeTerm::AtmosphericPressureChemicalIonization,
        FAB => IonizationTypeTerm::FastAtomBombardmentIonization,
        GD => IonizationTypeTerm::GlowDischargeIonization,
        EI => IonizationTypeTerm::ElectronIonization,
        MALDI => IonizationTypeTerm::MatrixAssistedLaserDesorptionIonization,
        CI => IonizationTypeTerm::ChemicalIonization,
        _ => IonizationTypeTerm::IonizationType,
    }
    .to_param()
    .into()
}

/// MS level from the scan event's MS order code.
fn ms_level_of(ms_order: i8) -> u8 {
    match ms_order {
        1..=10 => ms_order as u8,
        // neutral gain, neutral loss, parent scan
        -3..=-1 => 2,
        _ => 1,
    }
}

/// On/off code for "on" in scan event flags.
const ON: u8 = 0;

/// Voltage value layout codes.
const VOLTAGE_SINGLE: u8 = 1;
const VOLTAGE_RAMP: u8 = 2;
const VOLTAGE_SIM: u8 = 3;

/// FAIMS compensation voltages of a scan event. Source fragmentation values
/// come first in the shared value list, then compensation voltages.
fn compensation_voltages(ev: &RawScanEvent) -> Vec<f64> {
    let info = &ev.info;
    if info.compensation_voltage != ON {
        return Vec::new();
    }
    let vals = &ev.source_fragmentations;
    let offset = if info.source_fragmentation == ON {
        match info.source_fragmentation_type {
            VOLTAGE_SINGLE => 1,
            VOLTAGE_RAMP => 2,
            _ => 0,
        }
    } else {
        0
    };
    let n = match info.compensation_voltage_type {
        VOLTAGE_SINGLE => 1,
        VOLTAGE_RAMP => 2,
        VOLTAGE_SIM => vals.len().saturating_sub(offset),
        _ => 0,
    };
    vals.iter().skip(offset).take(n).copied().collect()
}

#[derive(Debug, Clone, Copy)]
struct Activation {
    /// Activation type code, see [`Reaction::activation_type`].
    kind: u32,
    energy: f64,
    supplemental: bool,
}

impl Activation {
    const CID: u32 = 0;
    const MPD: u32 = 1;
    const ECD: u32 = 2;
    const PQD: u32 = 3;
    const ETD: u32 = 4;
    const HCD: u32 = 5;
    const NETD: u32 = 9;
    const UVPD: u32 = 11;

    fn is_electron(&self) -> bool {
        matches!(self.kind, Self::ECD | Self::ETD)
    }
    fn is_collisional(&self) -> bool {
        matches!(self.kind, Self::CID | Self::HCD)
    }
}

/// One precursor level of an MSn scan.
#[derive(Debug, Clone)]
struct PrecursorInfo {
    mz: f64,
    charge: i32,
    parent_index: i32,
    lower: f64,
    target: f64,
    upper: f64,
    activations: Vec<Activation>,
}

/// Group reactions into activation blocks. Reactions flagged as multiple
/// activation are merged with the reaction that follows them. Blocks are
/// returned from the highest MS level down, each with the isolation width of
/// its first reaction that has one, carried over from lower levels when a
/// block has none.
fn reaction_blocks(reactions: &[Reaction]) -> Vec<(Vec<&Reaction>, Option<f64>)> {
    let width_of = |chunk: &[&Reaction]| chunk.iter().map(|r| r.isolation_width).find(|w| *w > 0.0);
    let mut blocks: Vec<(Vec<&Reaction>, Option<f64>)> = Vec::new();
    let mut chunk = Vec::new();
    for r in reactions.iter().rev() {
        chunk.push(r);
        if !r.multiple_activation() {
            let w = width_of(&chunk);
            blocks.push((std::mem::take(&mut chunk), w));
        }
    }
    if !chunk.is_empty() {
        let w = width_of(&chunk);
        blocks.push((chunk, w));
    }
    // fill missing widths from the lowest level upwards
    let mut last = None;
    for b in blocks.iter_mut().rev() {
        if b.1.is_some() {
            last = b.1;
        } else {
            b.1 = last;
        }
    }
    blocks
}

fn convert_activations(reactions: &[&Reaction]) -> Vec<Activation> {
    let mut acts: Vec<Activation> = reactions
        .iter()
        .map(|r| Activation {
            kind: r.activation_type(),
            energy: r.collision_energy,
            supplemental: false,
        })
        .collect();
    if acts.len() == 2 {
        if acts[0].is_collisional() && acts[1].is_electron() {
            acts.reverse();
        }
        if acts[0].is_electron() && acts[1].is_collisional() {
            acts[1].supplemental = true;
        }
    }
    acts
}

fn trailer_map(values: &[TrailerValue]) -> HashMap<&str, &TrailerValue> {
    values.iter().map(|t| (t.label.as_str(), t)).collect()
}

fn trailer_f64(map: &HashMap<&str, &TrailerValue>, key: &str) -> Option<f64> {
    map.get(key).map(|t| t.value.as_f64().unwrap_or(0.0))
}

fn trailer_i32(map: &HashMap<&str, &TrailerValue>, key: &str) -> Option<i32> {
    trailer_f64(map, key).map(|v| v.round() as i32)
}

const ISOLATION_WIDTH_KEYS: [&str; 9] = [
    "MS2 Isolation Width",
    "MS3 Isolation Width",
    "MS4 Isolation Width",
    "MS5 Isolation Width",
    "MS6 Isolation Width",
    "MS7 Isolation Width",
    "MS8 Isolation Width",
    "MS9 Isolation Width",
    "MS10 Isolation Width",
];

/// A Thermo RAW file reader that does not depend on the .NET runtime.
#[derive(Clone)]
pub struct ThermoNativeReaderType<
    C: CentroidLike + From<CentroidPeak> = CentroidPeak,
    D: DeconvolutedCentroidLike = DeconvolutedPeak,
> {
    pub path: Option<PathBuf>,
    pub detail_level: DetailLevel,
    raw: RawFile,
    index: usize,
    centroiding: bool,
    load_extended_spectrum_data: bool,
    ms_levels: Vec<u8>,
    spectrum_index: OffsetIndex,
    file_description: FileDescription,
    instrument_configurations: HashMap<u32, InstrumentConfiguration>,
    components_to_instrument_id: HashMap<MassAnalyzer, u32>,
    softwares: Vec<Software>,
    samples: Vec<Sample>,
    data_processings: Vec<DataProcessing>,
    ms_run: MassSpectrometryRun,
    _c: PhantomData<C>,
    _d: PhantomData<D>,
}

/// [`ThermoNativeReaderType`] with the default peak types.
pub type ThermoNativeReader = ThermoNativeReaderType<CentroidPeak, DeconvolutedPeak>;

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> ThermoNativeReaderType<C, D> {
    /// Open a file by path. This computes the SHA-1 checksum of the file for
    /// the file description.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn new<P: Into<PathBuf>>(path: P) -> io::Result<Self> {
        let path: PathBuf = path.into();
        let raw = RawFile::open_path(&path)?;
        let name = path.file_name().map(|s| s.to_string_lossy().to_string());
        let location = format!("file://{}", path.canonicalize()?.parent().unwrap().display());
        let sha1 = crate::io::utils::checksum_file(&path)?;
        let mut this = Self::build(raw, name, Some(location), Some(sha1))?;
        this.path = Some(path);
        Ok(this)
    }

    /// Open a file by path without computing its SHA-1 checksum, which reads
    /// the whole file; the file description then carries no checksum.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn new_without_checksum<P: Into<PathBuf>>(path: P) -> io::Result<Self> {
        let path: PathBuf = path.into();
        let raw = RawFile::open_path(&path)?;
        let name = path.file_name().map(|s| s.to_string_lossy().to_string());
        let location = format!("file://{}", path.canonicalize()?.parent().unwrap().display());
        let mut this = Self::build(raw, name, Some(location), None)?;
        this.path = Some(path);
        Ok(this)
    }

    /// Open a file by path with the given detail level and vendor centroiding.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn new_with_detail_level_and_centroiding<P: Into<PathBuf>>(
        path: P,
        detail_level: DetailLevel,
        centroiding: bool,
    ) -> io::Result<Self> {
        let mut this = Self::new(path)?;
        this.detail_level = detail_level;
        this.centroiding = centroiding;
        Ok(this)
    }

    /// Read the next spectrum of the iteration.
    pub fn read_next_spectrum(&mut self) -> Option<MultiLayerSpectrum<C, D>> {
        self.next()
    }

    /// Open from any byte source, e.g. an in-memory buffer. No checksum is
    /// computed.
    pub fn from_source(src: Arc<dyn ByteSource>, name: Option<String>) -> io::Result<Self> {
        let raw = RawFile::open(src)?;
        Self::build(raw, name, None, None)
    }

    fn build(raw: RawFile, name: Option<String>, location: Option<String>, sha1: Option<String>) -> io::Result<Self> {
        let first = raw.first_scan();
        let n = raw.num_scans();
        let mut ms_levels = Vec::with_capacity(n);
        for i in 0..n {
            let ev = raw.scan_event(first + i as i32)?;
            ms_levels.push(ms_level_of(ev.info.ms_order));
        }
        let mut spectrum_index = OffsetIndex::new("spectrum".to_string());
        for i in 0..n {
            spectrum_index.insert(make_native_id(i), i as u64);
        }
        let file_description = Self::make_file_description(&ms_levels, name.as_deref(), location, sha1);
        let (sw, instrument_configurations, components_to_instrument_id) = Self::make_instrument_configuration(&raw);
        let ms_run = Self::make_ms_run(&raw, name.as_deref());
        let samples = vec![{
            let id = raw.preamble.sequence.sample_id.clone();
            Sample::new(id.clone(), Some(id), Vec::new())
        }];
        Ok(Self {
            path: None,
            detail_level: DetailLevel::Full,
            raw,
            index: 0,
            centroiding: false,
            load_extended_spectrum_data: false,
            ms_levels,
            spectrum_index,
            file_description,
            instrument_configurations,
            components_to_instrument_id,
            softwares: vec![sw],
            samples,
            data_processings: Vec::new(),
            ms_run,
            _c: PhantomData,
            _d: PhantomData,
        })
    }

    /// The underlying native decoder.
    pub fn raw(&self) -> &RawFile {
        &self.raw
    }

    pub fn len(&self) -> usize {
        self.ms_levels.len()
    }

    pub fn is_empty(&self) -> bool {
        self.ms_levels.is_empty()
    }

    /// Whether profile spectra are replaced by centroids: the instrument's
    /// own for FT profile scans, and for other profile scans (ion trap,
    /// legacy formats) centroids computed as Thermo's library computes them
    /// (see [`super::centroid`]).
    pub fn get_centroiding(&self) -> bool {
        self.centroiding
    }

    pub fn set_centroiding(&mut self, value: bool) {
        self.centroiding = value
    }

    /// Whether per-peak charge, baseline, noise and resolution arrays of the
    /// instrument's centroids are loaded into the binary data arrays.
    pub fn get_load_extended_spectrum_data(&self) -> bool {
        self.load_extended_spectrum_data
    }

    pub fn set_load_extended_spectrum_data(&mut self, value: bool) {
        self.load_extended_spectrum_data = value
    }

    /// Add the instrument centroids' annotation arrays, as the .NET backend
    /// does. The noise array is stored under the signal to noise array type,
    /// matching the .NET backend.
    fn add_extended_arrays(&self, scan: i32, arrays: &mut BinaryArrayMap) -> io::Result<()> {
        // Only FT packets carry annotated label peaks.
        if !matches!(self.raw.scan_index(scan)?.packet_layout(), 20 | 21) {
            return Ok(());
        }
        let peaks = self.raw.label_peaks(scan)?;
        if peaks.is_empty() {
            return Ok(());
        }
        let mut charge = DataArray::from_name_type_size(&ArrayType::ChargeArray, BinaryDataArrayType::Int32, peaks.len());
        for p in peaks.iter() {
            charge.push(p.charge as i32).unwrap();
        }
        arrays.add(charge);
        let float_array = |t: &ArrayType, vals: Vec<f32>| {
            let mut a = DataArray::from_name_type_size(t, BinaryDataArrayType::Float32, vals.len() * 4);
            a.extend(&vals).unwrap();
            a
        };
        arrays.add(float_array(&ArrayType::BaselineArray, peaks.iter().map(|p| p.baseline).collect()));
        arrays.add(float_array(&ArrayType::SignalToNoiseArray, peaks.iter().map(|p| p.noise).collect()));
        arrays.add(float_array(&ArrayType::ResolutionArray, peaks.iter().map(|p| p.resolution).collect()));
        Ok(())
    }

    fn make_file_description(
        ms_levels: &[u8],
        name: Option<&str>,
        location: Option<String>,
        sha1: Option<String>,
    ) -> FileDescription {
        let mut sf = SourceFile {
            name: name.unwrap_or_default().to_string(),
            location: location.unwrap_or_default(),
            id: SOURCE_FILE_ID.to_string(),
            file_format: Some(ControlledVocabulary::MS.const_param_ident("Thermo RAW format", 1000563).into()),
            id_format: Some(ControlledVocabulary::MS.const_param_ident("Thermo nativeID format", 1000768).into()),
            ..Default::default()
        };
        if let Some(sha1) = sha1 {
            sf.add_param(ControlledVocabulary::MS.param_val(1000569, "SHA-1", sha1));
        }
        let mut contents = Vec::new();
        if ms_levels.iter().any(|l| *l == 1) {
            contents.push(param!("MS1 spectrum", 1000579).into())
        }
        if ms_levels.iter().any(|l| *l > 1) {
            contents.push(param!("MSn spectrum", 1000580).into())
        }
        FileDescription::new(contents, vec![sf])
    }

    fn make_ms_run(raw: &RawFile, name: Option<&str>) -> MassSpectrometryRun {
        let ft = &raw.preamble.header.created.time_stamp;
        let ticks = ((ft.dw_high_date_time as u32 as u64) << 32) | (ft.dw_low_date_time as u32 as u64);
        // FILETIME: 100 ns ticks since 1601-01-01 UTC
        let secs = (ticks / 10_000_000) as i64 - 11_644_473_600;
        let nanos = ((ticks % 10_000_000) * 100) as i32;
        MassSpectrometryRun {
            default_instrument_id: Some(0),
            default_source_file_id: Some(SOURCE_FILE_ID.to_string()),
            id: name.map(|s| s.split('.').next().unwrap().to_string()),
            start_time: if ticks == 0 { None } else { jiff::Timestamp::new(secs, nanos).ok() },
            ..Default::default()
        }
    }

    fn make_instrument_configuration(
        raw: &RawFile,
    ) -> (Software, HashMap<u32, InstrumentConfiguration>, HashMap<MassAnalyzer, u32>) {
        let mut configs = HashMap::new();
        let mut components_to_instrument_id = HashMap::new();
        let Some(dev) = raw.ms() else {
            return (Software::default(), configs, components_to_instrument_id);
        };
        let inst = &dev.instrument;
        let mut sw = Software {
            id: "thermo_xcalibur".to_string(),
            version: inst.software_version.clone(),
            ..Default::default()
        };
        sw.add_param(ControlledVocabulary::MS.const_param_ident("Xcalibur", 1000532).into());

        let model_type = parse_instrument_model(&inst.model);
        let serial = ControlledVocabulary::MS.param_val(1000529, "instrument serial number", inst.serial_number.clone());
        // Each non-empty device method text becomes a "customization" param.
        let method_texts: Vec<Param> = match raw.instrument_method() {
            Ok(m) => m
                .map(|m| m.devices)
                .unwrap_or_default()
                .into_iter()
                .filter(|d| !d.text.is_empty())
                .map(|d| ControlledVocabulary::MS.param_val(1000032, "customization", d.text))
                .collect(),
            Err(e) => {
                log::warn!("Failed to read the embedded instrument method: {e}");
                Vec::new()
            }
        };

        // Distinct (analyzer, ionization) pairs of the scan event templates,
        // in order of first appearance.
        let mut pairs: Vec<(MassAnalyzer, u8)> = Vec::new();
        if let Some(ms) = &dev.ms {
            for ev in ms.segments.iter().flatten() {
                let key = (MassAnalyzer::from_code(ev.info.mass_analyzer_type), ev.info.ionization_mode);
                if !pairs.contains(&key) {
                    pairs.push(key);
                }
            }
        }
        // Numbered in reverse order of first appearance, matching the .NET
        // backend, so configuration ids agree between the two readers.
        pairs.reverse();
        for (i, (analyzer, ionization)) in pairs.iter().enumerate() {
            if *analyzer == MassAnalyzer::Unknown {
                continue;
            }
            let mut config = InstrumentConfiguration::default();
            config.extend_params(method_texts.iter().cloned().chain([serial.clone(), model_type.to_param()]));
            let source = config.new_component(ComponentType::IonSource);
            source.extend_params(ionization_inlet(*ionization));
            source.add_param(ionization_term(*ionization));
            let a = config.new_component(ComponentType::Analyzer);
            a.add_param(analyzer.term().to_param().into());
            let d = config.new_component(ComponentType::Detector);
            d.add_param(analyzer.detector().to_param().into());
            config.software_reference = sw.id.clone();
            config.id = i as u32;
            components_to_instrument_id.insert(*analyzer, i as u32);
            configs.insert(i as u32, config);
        }

        // Fall back to the instrument model tables, with the ionization mode
        // of the first scan.
        let first_ionization = raw.scan_event(raw.first_scan()).ok().map(|e| e.info.ionization_mode);
        if let (true, Some(ionization)) = (configs.is_empty(), first_ionization) {
            let mut source = crate::meta::Component {
                component_type: ComponentType::IonSource,
                ..Default::default()
            };
            source.extend_params(ionization_inlet(ionization));
            source.add_param(ionization_term(ionization));
            for (i, mut config) in create_instrument_configurations(model_type, source).into_iter().enumerate() {
                config.extend_params(method_texts.iter().cloned().chain([model_type.to_param(), serial.clone()]));
                config.id = i as u32;
                config.software_reference = sw.id.clone();
                if let Some(term) = config.iter().rev().flat_map(|c| c.mass_analyzer()).next() {
                    components_to_instrument_id.insert(MassAnalyzer::from_term(&term), i as u32);
                }
                configs.insert(i as u32, config);
            }
        }
        if configs.is_empty() {
            Self::configurations_by_parts(model_type, &method_texts, &serial, &sw, &mut configs, &mut components_to_instrument_id);
        }
        (sw, configs, components_to_instrument_id)
    }

    fn configurations_by_parts(
        model_type: InstrumentModelType,
        method_texts: &[Param],
        serial: &Param,
        sw: &Software,
        configs: &mut HashMap<u32, InstrumentConfiguration>,
        ids: &mut HashMap<MassAnalyzer, u32>,
    ) {
        let analyzers = instrument_model_to_mass_analyzers(model_type);
        let sources = instrument_model_to_ion_sources(model_type);
        let detectors = instrument_model_to_detector(model_type);
        let mut i = 0;
        for ionization in sources.iter() {
            for (analyzer, detector) in analyzers.iter().zip(detectors.iter()) {
                let mut config = InstrumentConfiguration::default();
                config.extend_params(method_texts.iter().cloned().chain([serial.clone(), model_type.to_param()]));
                config.new_component(ComponentType::IonSource).add_param(ionization.into());
                config.new_component(ComponentType::Analyzer).add_param(analyzer.into());
                config.new_component(ComponentType::Detector).add_param(detector.into());
                config.software_reference = sw.id.clone();
                config.id = i;
                ids.insert(MassAnalyzer::from_term(analyzer), i);
                configs.insert(i, config);
                i += 1;
            }
        }
    }

    fn instrument_configuration_for(&self, analyzer: MassAnalyzer) -> u32 {
        if let Some(id) = self.components_to_instrument_id.get(&analyzer) {
            return *id;
        }
        let mode = std::env::var("MZDATA_IGNORE_UNKNOWN_INSTRUMENT").unwrap_or_else(|_| "error".into());
        match mode.as_str() {
            "ignore" => {
                log::error!("Failed to map instrument configuration for {analyzer:?}, using the first configuration");
                0
            }
            "silent" => 0,
            _ => panic!(
                "Failed to map instrument configuration for {analyzer:?} from among {:?}. To allow this with a warning, set env var MZDATA_IGNORE_UNKNOWN_INSTRUMENT=ignore",
                self.components_to_instrument_id
            ),
        }
    }

    /// Most recent earlier scan with a lower MS level (scan number), or 0.
    fn previous_precursor_scan(&self, scan: i32, ms_level: u8) -> i32 {
        let first = self.raw.first_scan();
        let mut i = scan - 1;
        while i > 0 {
            let k = (i - first) as usize;
            if self.ms_levels.get(k).copied().unwrap_or(1) < ms_level {
                return i;
            }
            i -= 1;
        }
        i
    }

    fn precursors(&self, scan: i32, ms_level: u8, ev: &RawScanEvent, trailer: &HashMap<&str, &TrailerValue>) -> Vec<PrecursorInfo> {
        let mut out = Vec::new();
        if ms_level <= 1 {
            return out;
        }
        let mass_of = |i: usize| ev.reactions.get(i).map(|r| r.precursor_mass).unwrap_or(0.0);
        let mut master = trailer_i32(trailer, "Master Scan Number").unwrap_or(-1);
        if master > 0 {
            master -= 1;
        }
        let mut mono = trailer_f64(trailer, "Monoisotopic M/Z").unwrap_or(0.0);
        let charge = trailer_i32(trailer, "Charge State").unwrap_or(0);

        let mut blocks = reaction_blocks(&ev.reactions).into_iter();
        let mut level = ms_level;
        while level > 1 {
            let l = level as usize;
            if mono == 0.0 {
                mono = mass_of(l - 2);
            }
            if master == -1 {
                master = self.previous_precursor_scan(scan, level);
                if master > 0 {
                    master -= 1;
                }
            }
            let iso_width = ISOLATION_WIDTH_KEYS
                .get(l - 2)
                .and_then(|k| trailer_f64(trailer, k))
                .unwrap_or(0.0);
            let (chunk, block_width) = blocks.next().unwrap_or_default();
            let activations = convert_activations(&chunk);
            let r = chunk.iter().find(|r| r.isolation_width > 0.0);
            let width = block_width.unwrap_or(0.0).max(iso_width);
            let center = r.map(|r| r.precursor_mass).unwrap_or_else(|| mass_of(l - 2));
            let offset = r.map(|r| r.isolation_width_offset).unwrap_or(0.0);
            out.push(PrecursorInfo {
                mz: mono,
                charge,
                parent_index: master,
                lower: center + offset - width / 2.0,
                target: center,
                upper: center + offset + width / 2.0,
                activations,
            });
            level -= 1;
            mono = 0.0;
            if master != -1 {
                let parent_trailer = self.raw.trailer_extra(master + 1).unwrap_or_default();
                master = trailer_i32(&trailer_map(&parent_trailer), "Master Scan Number").unwrap_or(-1);
                if master > 0 {
                    master -= 1;
                }
            }
        }
        out
    }

    fn populate_precursor(&self, p: &PrecursorInfo, precursor: &mut Precursor) {
        let ion = SelectedIon {
            mz: p.mz,
            intensity: 0.0,
            charge: if p.charge == 0 { None } else { Some(p.charge) },
            ..Default::default()
        };
        *precursor.ion_mut().unwrap() = ion;

        let activation = &mut precursor.activation;
        // Only the first two activations are reported, and activations with an
        // untranslatable method or zero energy are dropped, as in the .NET
        // backend.
        for act in p.activations.iter().take(2) {
            let method = match act.kind {
                Activation::CID if act.supplemental => DissociationMethodTerm::SupplementalCollisionInducedDissociation,
                Activation::CID => DissociationMethodTerm::CollisionInducedDissociation,
                Activation::HCD if act.supplemental => {
                    DissociationMethodTerm::SupplementalBeamTypeCollisionInducedDissociation
                }
                Activation::HCD => DissociationMethodTerm::BeamTypeCollisionInducedDissociation,
                Activation::ECD => DissociationMethodTerm::ElectronCaptureDissociation,
                Activation::ETD => DissociationMethodTerm::ElectronTransferDissociation,
                Activation::NETD => DissociationMethodTerm::NegativeElectronTransferDissociation,
                // The following are not translated by the .NET backend.
                Activation::MPD => DissociationMethodTerm::Photodissociation,
                Activation::PQD => DissociationMethodTerm::PulsedQDissociation,
                Activation::UVPD => DissociationMethodTerm::UltravioletPhotodissociation,
                k => {
                    log::debug!("No activation translation for activation type {k}");
                    continue;
                }
            };
            if act.energy == 0.0 {
                continue;
            }
            if act.supplemental {
                activation.add_param(
                    Param::builder()
                        .name("supplemental collision energy")
                        .curie(mzdata_param::curie!(MS:1002680))
                        .value(act.energy)
                        .unit(Unit::Electronvolt)
                        .build(),
                );
            } else {
                activation.energy = act.energy as f32;
            }
            activation.methods_mut().push(method);
        }

        let w = &mut precursor.isolation_window;
        w.lower_bound = p.lower as f32;
        w.target = p.target as f32;
        w.upper_bound = p.upper as f32;
        *w.unit_mut() = Unit::MZ;
        w.flags = IsolationWindowState::Complete;

        precursor.precursor_id = Some(make_native_id(p.parent_index.max(0) as usize));
    }

    fn populate_scan_event(&self, ev: &RawScanEvent, low: f64, high: f64, trailer: &HashMap<&str, &TrailerValue>, event: &mut ScanEvent) {
        event.injection_time = trailer_f64(trailer, "Ion Injection Time (ms)").unwrap_or(0.0) as f32;
        event.scan_windows.push(ScanWindow::new(low as f32, high as f32));
        let cvs = compensation_voltages(ev);
        let volt = |acc, name: &str, v: f64| {
            let mut p = ControlledVocabulary::MS.param_val(acc, name, v as f32);
            p.unit = Unit::Volt;
            p
        };
        match cvs.len() {
            0 => {}
            1 => event.add_param(volt(1001580, "FAIMS compensation voltage", cvs[0])),
            2 => {
                event.add_param(volt(1003450, "FAIMS compensation voltage ramp start", cvs[0]));
                event.add_param(volt(1003451, "FAIMS compensation voltage ramp end", cvs[1]));
            }
            _ => {
                for v in cvs {
                    event.add_param(volt(1001580, "FAIMS compensation voltage", v));
                }
            }
        }
        let resolution = match trailer_f64(trailer, "Orbitrap Resolution") {
            Some(r) => r,
            None => trailer_f64(trailer, "FT Resolution").unwrap_or(0.0),
        };
        if resolution > 0.0 {
            event.add_param(ControlledVocabulary::MS.param_val(1000011, "mass resolution", resolution as f32));
        }
        // 0 when absent, as in the .NET backend.
        let scan_event_number = trailer_i32(trailer, "Scan Event").unwrap_or(0);
        event.add_param(ControlledVocabulary::MS.param_val(1000616, "preset scan configuration", scan_event_number));
        event.instrument_configuration_id =
            self.instrument_configuration_for(MassAnalyzer::from_code(ev.info.mass_analyzer_type));
    }

    fn data_arrays(mz: &[f64], intensity: &[f64]) -> BinaryArrayMap {
        let mut arrays = BinaryArrayMap::default();
        let mut mz_array = DataArray::from_name_type_size(
            &ArrayType::MZArray,
            BinaryDataArrayType::Float64,
            mz.len() * BinaryDataArrayType::Float64.size_of(),
        );
        mz_array.unit = Unit::MZ;
        mz_array.extend(mz).unwrap();
        arrays.add(mz_array);
        let ints: Vec<f32> = intensity.iter().map(|v| *v as f32).collect();
        let mut int_array = DataArray::from_name_type_size(
            &ArrayType::IntensityArray,
            BinaryDataArrayType::Float32,
            ints.len() * BinaryDataArrayType::Float32.size_of(),
        );
        int_array.unit = Unit::DetectorCounts;
        int_array.extend(&ints).unwrap();
        arrays.add(int_array);
        arrays
    }

    /// Build the spectrum at `index` (0-based).
    pub fn get_spectrum(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
        match self.read_spectrum(index) {
            Ok(s) => Some(s),
            Err(e) => {
                log::error!("Failed to read spectrum {index}: {e}");
                None
            }
        }
    }

    fn read_spectrum(&self, index: usize) -> io::Result<MultiLayerSpectrum<C, D>> {
        if index >= self.len() {
            return Err(io::Error::new(io::ErrorKind::NotFound, format!("spectrum index {index} out of range")));
        }
        let scan = self.raw.first_scan() + index as i32;
        let idx = self.raw.scan_index(scan)?.clone();
        let ev = self.raw.scan_event(scan)?;
        let ms_level = self.ms_levels[index];
        let trailer_values = self.raw.trailer_extra(scan)?;
        let trailer = trailer_map(&trailer_values);
        let is_centroid = self.raw.is_centroid_scan(scan)?;

        let mut spec = MultiLayerSpectrum::<C, D>::default();
        spec.description.index = index;
        spec.description.id = make_native_id(index);
        spec.description.ms_level = ms_level;
        spec.description.polarity = match ev.info.polarity {
            0 => ScanPolarity::Negative,
            1 => ScanPolarity::Positive,
            _ => ScanPolarity::Unknown,
        };
        spec.description.signal_continuity = if self.centroiding || is_centroid {
            SignalContinuity::Centroid
        } else {
            SignalContinuity::Profile
        };
        for p in self.precursors(scan, ms_level, &ev, &trailer) {
            let mut prec = Precursor::default();
            self.populate_precursor(&p, &mut prec);
            spec.description.precursor.push(prec);
        }
        let event = spec.description.acquisition.first_scan_mut().unwrap();
        event.start_time = idx.start_time;
        self.populate_scan_event(&ev, idx.low_mass, idx.high_mass, &trailer, event);
        let mut p: Param = param!("filter string", 1000512).into();
        p.value = super::filter::filter_string(&ev, self.raw.filter_mass_precision()).into();
        event.add_param(p);

        if !matches!(self.detail_level, DetailLevel::MetadataOnly) {
            let (mz, intensity) = if self.centroiding && !is_centroid {
                if idx.packet_layout() == super::packets::FT_PROFILE {
                    // FT scans carry the instrument's own centroids
                    let peaks = self.raw.label_peaks(scan)?;
                    (peaks.iter().map(|p| p.mass).collect(), peaks.iter().map(|p| p.intensity).collect())
                } else {
                    // other profile scans store none: compute them as
                    // Thermo's library does
                    self.raw.computed_centroids(scan)?.unwrap_or_default()
                }
            } else {
                let pts = self.raw.scan_points(scan)?;
                (pts.mz, pts.intensity)
            };
            if spec.signal_continuity() == SignalContinuity::Centroid {
                let peaks: Vec<C> = mz
                    .iter()
                    .zip(intensity.iter())
                    .map(|(m, i)| C::from(CentroidPeak::new(*m, *i as f32, 0)))
                    .collect();
                spec.peaks = Some(PeakSetVec::<C, MZ>::from(peaks));
                if self.load_extended_spectrum_data {
                    let mut arrays = BinaryArrayMap::new();
                    self.add_extended_arrays(scan, &mut arrays)?;
                    spec.arrays = Some(arrays);
                }
            } else {
                let mut arrays = Self::data_arrays(&mz, &intensity);
                if self.load_extended_spectrum_data {
                    self.add_extended_arrays(scan, &mut arrays)?;
                }
                spec.arrays = Some(arrays);
            }
        }

        spec.update_summaries();
        for t in trailer_values.iter() {
            let text = t.text.trim();
            if text.is_empty() {
                continue;
            }
            let nonzero = text.parse::<f64>() != Ok(0.0);
            let keep = match t.label.as_str() {
                "Micro Scan Count" | "Scan Segment" | "Scan Event" => true,
                "Monoisotopic M/Z" | "HCD Energy eV" | "HCD Energy" => ms_level > 1 && nonzero,
                _ => false,
            };
            if keep {
                let name = format!("[Thermo Trailer Extra]{}", t.label);
                spec.params_mut().push(Param::new_key_value(name, text.parse::<Value>().unwrap()));
            }
        }
        Ok(spec)
    }

    fn trace(&self, base_peak: bool) -> Chromatogram {
        let mut times = Vec::with_capacity(self.len());
        let mut ints = Vec::with_capacity(self.len());
        if let Some(ms) = self.raw.ms().and_then(|d| d.ms.as_ref()) {
            for e in ms.scan_index.iter() {
                times.push(e.start_time);
                ints.push(if base_peak { e.base_peak_intensity } else { e.tic } as f32);
            }
        }
        let mut arrays = BinaryArrayMap::default();
        let mut t = DataArray::from_name_type_size(
            &ArrayType::TimeArray,
            BinaryDataArrayType::Float64,
            times.len() * BinaryDataArrayType::Float64.size_of(),
        );
        t.unit = Unit::Minute;
        t.extend(&times).unwrap();
        arrays.add(t);
        let mut i = DataArray::from_name_type_size(
            &ArrayType::IntensityArray,
            BinaryDataArrayType::Float32,
            ints.len() * BinaryDataArrayType::Float32.size_of(),
        );
        i.unit = Unit::DetectorCounts;
        i.extend(&ints).unwrap();
        arrays.add(i);
        let descr = if base_peak {
            ChromatogramDescription {
                id: "BPC".to_string(),
                chromatogram_type: ChromatogramType::BasePeakChromatogram,
                ..Default::default()
            }
        } else {
            ChromatogramDescription {
                id: "TIC".to_string(),
                chromatogram_type: ChromatogramType::TotalIonCurrentChromatogram,
                ..Default::default()
            }
        };
        Chromatogram::new(descr, arrays)
    }

    pub fn get_tic(&mut self) -> Chromatogram {
        self.trace(false)
    }

    pub fn get_bpc(&mut self) -> Chromatogram {
        self.trace(true)
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> Iterator for ThermoNativeReaderType<C, D> {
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

    fn nth(&mut self, n: usize) -> Option<Self::Item> {
        self.index += n;
        self.next()
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> SpectrumSource<C, D, MultiLayerSpectrum<C, D>>
    for ThermoNativeReaderType<C, D>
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
        let offset = self.spectrum_index.get(id)?;
        self.get_spectrum(offset as usize)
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
    RandomAccessSpectrumIterator<C, D, MultiLayerSpectrum<C, D>> for ThermoNativeReaderType<C, D>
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
        match self._offset_of_time(time) {
            Some(i) => {
                self.index = i as usize;
                Ok(self)
            }
            None => Err(SpectrumAccessError::SpectrumNotFound),
        }
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MSDataFileMetadata for ThermoNativeReaderType<C, D> {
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
        Some(self.spectrum_index.len() as u64)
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
        self.path.as_ref().and_then(|p| p.file_name()).and_then(|s| s.to_str())
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> ChromatogramSource for ThermoNativeReaderType<C, D> {
    fn get_chromatogram_by_id(&mut self, id: &str) -> Option<Chromatogram> {
        match id {
            "TIC" => Some(self.get_tic()),
            "BPC" => Some(self.get_bpc()),
            _ => None,
        }
    }

    fn get_chromatogram_by_index(&mut self, index: usize) -> Option<Chromatogram> {
        match index {
            0 => Some(self.get_tic()),
            1 => Some(self.get_bpc()),
            _ => None,
        }
    }

    fn count_chromatograms(&self) -> usize {
        2
    }
}

#[cfg(not(target_arch = "wasm32"))]
impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MZFileReader<C, D, MultiLayerSpectrum<C, D>>
    for ThermoNativeReaderType<C, D>
{
    fn construct_index_from_stream(&mut self) -> u64 {
        self.len() as u64
    }

    /// Reads from the open file handle; no checksum or file name is recorded.
    fn open_file(source: std::fs::File) -> io::Result<Self> {
        Self::from_source(Arc::new(super::bytes::FileSource::from_file(source)?), None)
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
    use super::*;
    #[cfg(feature = "mzml")]
    use crate::MzMLReader;

    /// Compare with a ProteoWizard conversion of the same file.
    #[cfg(feature = "mzml")]
    #[test]
    fn test_vs_mzml() -> io::Result<()> {
        let reader = ThermoNativeReader::open_path("./test/data/small.RAW")?;
        let ref_reader = MzMLReader::open_path("./test/data/small.mzML")?;

        let spectra: Vec<_> = reader.collect();
        let ref_spectra: Vec<_> = ref_reader.collect();

        assert_eq!(spectra.len(), ref_spectra.len());

        spectra.iter().zip(ref_spectra.iter()).for_each(|(s, r)| {
            assert_eq!(s.id(), r.id());
            assert_eq!(s.index(), r.index());
            assert_eq!(s.ms_level(), r.ms_level());
            assert!(
                (s.start_time() - r.start_time()).abs() < 1e-3,
                "{} - {} = {}",
                s.start_time(),
                r.start_time(),
                s.start_time() - r.start_time()
            );
            if s.ms_level() == 2 {
                let prec_s = s.precursor().unwrap();
                let prec_r = r.precursor().unwrap();
                assert_eq!(prec_r.precursor_id, prec_s.precursor_id);
                assert_eq!(prec_r.activation, prec_s.activation);
                assert_eq!(prec_r.isolation_window, prec_s.isolation_window);

                let ps = s.precursor().unwrap().ion().unwrap();
                let pr = r.precursor().unwrap().ion().unwrap();
                assert!(
                    (ps.mz() - pr.mz()).abs() < 1e-3,
                    "{} - {} = {}",
                    ps.mz(),
                    pr.mz(),
                    ps.mz() - pr.mz()
                );
                assert_eq!(ps.charge, pr.charge);
            }
        });

        for i in [0, 1, 3, 5, 10, 20, 30] {
            let s1 = &spectra[i];
            let r1 = &ref_spectra[i];

            if s1.raw_arrays().is_some() {
                let as1 = s1.raw_arrays().unwrap();
                let ar1 = r1.raw_arrays().unwrap();

                assert_eq!(as1.mzs().unwrap().len(), ar1.mzs().unwrap().len());
                as1.mzs()
                    .unwrap()
                    .iter()
                    .enumerate()
                    .zip(ar1.mzs().unwrap().iter())
                    .for_each(|((i, s), r)| {
                        assert!((s - r).abs() < 1e-3, "[{i}]{s} - {r} = {}", s - r);
                    });
                assert_eq!(as1.intensities().unwrap().len(), as1.mzs().unwrap().len());
                as1.intensities()
                    .unwrap()
                    .iter()
                    .enumerate()
                    .zip(ar1.intensities().unwrap().iter())
                    .for_each(|((i, s), r)| {
                        assert!((s - r).abs() < 1e-3, "[{i}]{s} - {r} = {}", s - r);
                    });
            } else {
                for (i, (a, b)) in s1.peaks().iter().zip(r1.peaks().iter()).enumerate() {
                    let e = a.mz - b.mz;
                    assert!(e.abs() < 1e-3, "[{i}]{} - {} = {e}", a.mz, b.mz);
                    let e = a.intensity - b.intensity;
                    assert!(
                        e.abs() < 1e-3,
                        "[{i}]{} - {} = {e}",
                        a.intensity,
                        b.intensity
                    );
                }
            }
        }

        Ok(())
    }

    #[test]
    fn test_read_small() -> io::Result<()> {
        let mut reader = ThermoNativeReader::open_path("./test/data/small.RAW")?;
        assert_eq!(reader.len(), 48);
        let levels: Vec<u8> = reader.iter().map(|s| s.ms_level()).collect();
        assert_eq!(levels.iter().filter(|l| **l == 1).count(), 14);
        assert_eq!(levels.iter().filter(|l| **l == 2).count(), 34);

        let scan = reader.get_spectrum_by_index(0).unwrap();
        assert_eq!(scan.id(), "controllerType=0 controllerNumber=1 scan=1");
        assert_eq!(scan.signal_continuity(), SignalContinuity::Profile);
        assert!(scan.arrays.as_ref().unwrap().mzs()?.len() > 0);

        let scan = reader.get_spectrum_by_index(2).unwrap();
        assert_eq!(scan.ms_level(), 2);
        assert_eq!(scan.signal_continuity(), SignalContinuity::Centroid);
        let prec = scan.precursor().unwrap();
        assert!(prec.ion().unwrap().mz > 0.0);
        assert_eq!(reader.instrument_configurations().len(), 2);
        Ok(())
    }
}
