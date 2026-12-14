//! Reader for Agilent MassHunter `.d` directories (`AcqData/MSScan.bin` and
//! its payload files).
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::marker::PhantomData;
use std::path::{Path, PathBuf};

use mzpeaks::{peak_set::PeakSetVec, CentroidPeak, DeconvolutedPeak, MZ};

use crate::io::{traits::ChromatogramSource, DetailLevel, OffsetIndex};
use crate::meta::{
    Component, ComponentType, DataProcessing, FileDescription, InstrumentConfiguration, MassSpectrometryRun,
    Sample, Software, SourceFile,
};
use crate::params::{ControlledVocabulary, Unit};
use crate::prelude::*;
use crate::spectrum::{
    ArrayType, BinaryArrayMap, BinaryDataArrayType, Chromatogram, ChromatogramDescription, ChromatogramType,
    DataArray, IsolationWindowState, MultiLayerSpectrum, Precursor, ScanPolarity, ScanWindow, SelectedIon,
    SignalContinuity,
};
use crate::Param;

use super::calibration::{Calibrations, TofCalibration};
use super::payload::{self, Points};
use super::scan::{ScanLayout, ScanRecord, SpectrumBlock};
use super::ims::{self, is_frame_schema};
use super::xml;

const PAYLOAD_HEADER: u64 = 68;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Find `name` in `dir`, ignoring case (older software writes lower case
/// file names).
fn find_ci(dir: &Path, name: &str) -> Option<PathBuf> {
    let exact = dir.join(name);
    if exact.exists() {
        return Some(exact);
    }
    std::fs::read_dir(dir)
        .ok()?
        .flatten()
        .find(|e| e.file_name().to_string_lossy().eq_ignore_ascii_case(name))
        .map(|e| e.path())
}

/// Whether `path` is an Agilent MassHunter `.d` directory with MS data.
pub fn is_agilent_d<P: AsRef<Path>>(path: P) -> bool {
    let path = path.as_ref();
    path.is_dir()
        && find_ci(path, "AcqData")
            .and_then(|a| find_ci(&a, "MSScan.bin"))
            .is_some()
}

/// Which payload file a group of spectrum blocks lives in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PayloadFile {
    Profile,
    Peak,
    /// The blocks point into a file that is not present (e.g. profile data
    /// removed to save space).
    Missing,
}

/// An entry of `Devices.xml`.
#[derive(Debug, Clone)]
pub struct Device {
    pub name: String,
    pub model: String,
    pub serial: String,
    pub device_type: i64,
}

/// MS device types of `Devices.xml`.
const DEVICE_TOF: i64 = 4;
const DEVICE_QQQ: i64 = 5;
const DEVICE_QTOF: i64 = 6;

/// The decoded contents of a `.d` directory, without the mzdata spectrum
/// model.
pub struct AgilentFile {
    pub path: PathBuf,
    acq_data: PathBuf,
    pub records: Vec<ScanRecord>,
    /// Payload file of each (`SpectrumFormatID`, descriptor slot) group
    pub block_files: HashMap<(i32, usize), PayloadFile>,
    pub devices: Vec<Device>,
    pub acquired_time: Option<String>,
    pub instrument_name: Option<String>,
    calibrations: Option<Calibrations>,
    profile: Option<File>,
    peak: Option<File>,
}

impl AgilentFile {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let path = path.as_ref().to_path_buf();
        let acq_data = find_ci(&path, "AcqData").ok_or_else(|| invalid(format!("{}: no AcqData", path.display())))?;
        let need = |name: &str| find_ci(&acq_data, name).ok_or_else(|| invalid(format!("AcqData/{name} not found")));

        let ims = find_ci(&acq_data, "IMSFrame.bin").is_some() && is_frame_schema(&need("MSScan.xsd")?);
        let (records, all_records) = if ims {
            let (drift, all) = ims::load(&acq_data, |n| find_ci(&acq_data, n))?;
            (drift, Some(all))
        } else {
            let scan_bin = std::fs::read(need("MSScan.bin")?)?;
            if scan_bin.len() < 0x5c || i32::from_le_bytes(scan_bin[0..4].try_into().unwrap()) != 257 {
                return Err(invalid("MSScan.bin: unknown header"));
            }
            let header_size = i32::from_le_bytes(scan_bin[0x58..0x5c].try_into().unwrap()) as u64;
            let msts = xml::parse_file(&need("MSTS.xml")?)?;
            let mut segs = Vec::new();
            msts.descendants("NumOfScans", &mut segs);
            let n_scans: usize = segs.iter().map(|e| e.text.trim().parse::<usize>().unwrap_or(0)).sum();
            let layout = ScanLayout::new(&need("MSScan.xsd")?, scan_bin.len() as u64, header_size, n_scans)?;
            let mut records = Vec::with_capacity(n_scans);
            for i in 0..n_scans {
                let o = header_size as usize + i * layout.stride;
                records.push(layout.record(&scan_bin[o..o + layout.stride])?);
            }
            (records, None)
        };
        let n_scans = records.len();
        let profile_path = find_ci(&acq_data, "MSProfile.bin");
        let peak_path = find_ci(&acq_data, "MSPeak.bin");
        let size = |p: &Option<PathBuf>| p.as_ref().and_then(|p| std::fs::metadata(p).ok()).map(|m| m.len()).unwrap_or(0);
        let block_files =
            assign_payload_files(all_records.as_ref().unwrap_or(&records), size(&profile_path), size(&peak_path))?;

        let devices = match find_ci(&acq_data, "Devices.xml") {
            Some(p) => {
                let root = xml::parse_file(&p)?;
                root.children_named("Device")
                    .map(|d| Device {
                        name: d.child_text("Name").unwrap_or_default().to_string(),
                        model: d.child_text("ModelNumber").unwrap_or_default().to_string(),
                        serial: d.child_text("SerialNumber").unwrap_or_default().to_string(),
                        device_type: d.child_text("Type").and_then(|t| t.parse().ok()).unwrap_or(-1),
                    })
                    .collect()
            }
            None => Vec::new(),
        };
        let (acquired_time, instrument_name) = match find_ci(&acq_data, "Contents.xml") {
            Some(p) => {
                let root = xml::parse_file(&p)?;
                (
                    root.child_text("AcquiredTime").map(|s| s.to_string()),
                    root.child_text("InstrumentName").map(|s| s.to_string()),
                )
            }
            None => (None, None),
        };
        let calibrations = match find_ci(&acq_data, "DefaultMassCal.xml") {
            // per scan calibrations are not read for IM-QTOF data
            Some(p) => Some(Calibrations::load(
                &p,
                if ims { None } else { find_ci(&acq_data, "MSMassCal.bin") }.as_deref(),
                n_scans,
            )?),
            None => None,
        };
        let open = |p: Option<PathBuf>| -> io::Result<Option<File>> {
            match p {
                Some(p) if size(&Some(p.clone())) > 0 => Ok(Some(File::open(p)?)),
                _ => Ok(None),
            }
        };
        Ok(Self {
            path,
            acq_data,
            records,
            block_files,
            devices,
            acquired_time,
            instrument_name,
            calibrations,
            profile: open(profile_path)?,
            peak: open(peak_path)?,
        })
    }

    /// The MS device of `Devices.xml`, if listed.
    pub fn ms_device(&self) -> Option<&Device> {
        self.devices.iter().find(|d| matches!(d.device_type, DEVICE_TOF | DEVICE_QQQ | DEVICE_QTOF))
    }

    /// Whether x values are flight times needing a calibration.
    fn is_tof(&self) -> bool {
        match self.ms_device().map(|d| d.device_type) {
            Some(DEVICE_TOF) | Some(DEVICE_QTOF) => true,
            Some(_) => false,
            None => self.calibrations.is_some(),
        }
    }

    pub fn calibration(&self, index: usize) -> Option<TofCalibration> {
        self.calibrations.as_ref()?.for_scan(index, self.records[index].calibration_id)
    }

    fn block_file(&self, b: &SpectrumBlock) -> PayloadFile {
        self.block_files.get(&(b.format_id, b.slot)).copied().unwrap_or(PayloadFile::Missing)
    }

    /// The scan's readable profile and peak blocks.
    pub fn blocks(&self, index: usize) -> (Option<&SpectrumBlock>, Option<&SpectrumBlock>) {
        let rec = &self.records[index];
        let find = |f: PayloadFile| rec.blocks.iter().find(|b| b.byte_count > 0 && self.block_file(b) == f);
        (find(PayloadFile::Profile), find(PayloadFile::Peak))
    }

    /// Decode a block of the scan at `index` to m/z and intensity.
    pub fn decode(&mut self, index: usize, block: &SpectrumBlock) -> io::Result<(Vec<f64>, Vec<f32>)> {
        let which = self.block_file(block);
        let file = match which {
            PayloadFile::Profile => self.profile.as_mut(),
            PayloadFile::Peak => self.peak.as_mut(),
            PayloadFile::Missing => None,
        }
        .ok_or_else(|| invalid("spectrum block in a missing payload file"))?;
        let mut buf = vec![0u8; block.byte_count as usize];
        file.seek(SeekFrom::Start(block.offset))?;
        file.read_exact(&mut buf)?;
        let tof = self.is_tof();
        let Points { x, intensity, tof: needs_cal } = match which {
            PayloadFile::Profile => payload::profile(&buf, block.point_count)?,
            _ => payload::peaks(&buf, block.point_count, tof)?,
        };
        let mz = if needs_cal {
            let cal = self
                .calibration(index)
                .ok_or_else(|| invalid(format!("scan {}: flight times without a mass calibration", self.records[index].scan_id)))?;
            x.iter().map(|t| cal.mz(*t)).collect()
        } else {
            x
        };
        Ok((mz, intensity))
    }
}

/// Assign each (format, slot) group of spectrum blocks to the payload file
/// it fills: the blocks of a file are contiguous from its 68 byte header to
/// its end. Groups that fit neither file point into a file that is absent.
fn assign_payload_files(
    records: &[ScanRecord],
    profile_size: u64,
    peak_size: u64,
) -> io::Result<HashMap<(i32, usize), PayloadFile>> {
    let mut groups: HashMap<(i32, usize), Vec<(u64, u64)>> = HashMap::new();
    for r in records {
        for b in &r.blocks {
            if b.byte_count > 0 {
                groups.entry((b.format_id, b.slot)).or_default().push((b.offset, b.byte_count));
            }
        }
    }
    let keys: Vec<(i32, usize)> = {
        let mut k: Vec<_> = groups.keys().copied().collect();
        k.sort();
        k
    };
    let tiles = |members: &[(i32, usize)], size: u64| -> bool {
        let mut blocks: Vec<(u64, u64)> = members.iter().flat_map(|k| groups[k].iter().copied()).collect();
        blocks.sort();
        blocks.dedup();
        if blocks.is_empty() {
            return true;
        }
        let mut at = PAYLOAD_HEADER;
        for (o, n) in blocks {
            if o != at {
                return false;
            }
            at += n;
        }
        at == size
    };
    let choices = [PayloadFile::Profile, PayloadFile::Peak, PayloadFile::Missing];
    let mut best: Option<(usize, Vec<PayloadFile>)> = None;
    let total = 3usize.pow(keys.len() as u32);
    for code in 0..total {
        let mut c = code;
        let assign: Vec<PayloadFile> = (0..keys.len())
            .map(|_| {
                let v = choices[c % 3];
                c /= 3;
                v
            })
            .collect();
        let members = |f: PayloadFile| -> Vec<(i32, usize)> {
            keys.iter().zip(&assign).filter(|(_, a)| **a == f).map(|(k, _)| *k).collect()
        };
        let (pm, km) = (members(PayloadFile::Profile), members(PayloadFile::Peak));
        if (pm.is_empty() || tiles(&pm, profile_size)) && (km.is_empty() || tiles(&km, peak_size)) {
            let missing = assign.iter().filter(|a| **a == PayloadFile::Missing).count();
            if best.as_ref().map(|b| missing < b.0).unwrap_or(true) {
                best = Some((missing, assign));
            } else if best.as_ref().map(|b| missing == b.0).unwrap_or(false) {
                return Err(invalid("spectrum blocks fit the payload files in more than one way"));
            }
        }
    }
    let (_, assign) = best.ok_or_else(|| invalid("spectrum blocks do not match the payload files"))?;
    for (k, a) in keys.iter().zip(&assign) {
        if *a == PayloadFile::Missing {
            log::warn!("spectrum blocks of format {} (slot {}) point into a missing payload file", k.0, k.1);
        }
    }
    Ok(keys.into_iter().zip(assign).collect())
}

/// An Agilent MassHunter `.d` reader.
pub struct AgilentReaderType<C: CentroidLike + From<CentroidPeak> = CentroidPeak, D: DeconvolutedCentroidLike = DeconvolutedPeak> {
    pub detail_level: DetailLevel,
    file: AgilentFile,
    index: usize,
    centroiding: bool,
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

/// [`AgilentReaderType`] with the default peak types.
pub type AgilentReader = AgilentReaderType<CentroidPeak, DeconvolutedPeak>;

fn native_id(scan_id: i64) -> String {
    format!("scanId={scan_id}")
}

/// `ScanType` codes, as observed with Agilent's reader's output.
const SCAN_FULL: i64 = 1;
const SCAN_SIM: i64 = 2;
const SCAN_MRM: i64 = 256;
const SCAN_PRODUCT_ION: i64 = 512;
const SCAN_NEUTRAL_LOSS: i64 = 2048;

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> AgilentReaderType<C, D> {
    pub fn new<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let file = AgilentFile::open(path)?;
        let mut spectrum_index = OffsetIndex::new("spectrum".to_string());
        for (i, r) in file.records.iter().enumerate() {
            spectrum_index.insert(native_id(r.scan_id), i as u64);
        }
        let file_description = Self::make_file_description(&file)?;
        let (softwares, ic) = Self::make_instrument(&file);
        let ms_run = MassSpectrometryRun {
            id: file.path.file_stem().map(|s| s.to_string_lossy().to_string()),
            default_instrument_id: Some(0),
            default_source_file_id: Some("MSScan.bin".to_string()),
            // only timestamps with a UTC offset; older files store local
            // time without a zone
            start_time: file.acquired_time.as_deref().and_then(|s| s.parse::<jiff::Timestamp>().ok()),
            ..Default::default()
        };
        Ok(Self {
            detail_level: DetailLevel::Full,
            file,
            index: 0,
            centroiding: false,
            spectrum_index,
            file_description,
            instrument_configurations: HashMap::from([(0, ic)]),
            softwares,
            samples: Vec::new(),
            data_processings: Vec::new(),
            ms_run,
            _c: PhantomData,
            _d: PhantomData,
        })
    }

    fn make_file_description(file: &AgilentFile) -> io::Result<FileDescription> {
        let mut source_files = Vec::new();
        for name in ["MSScan.bin", "MSProfile.bin", "MSPeak.bin"] {
            let Some(p) = find_ci(&file.acq_data, name) else { continue };
            let mut sf = SourceFile {
                id: name.to_string(),
                name: p.file_name().unwrap().to_string_lossy().to_string(),
                location: format!("file://{}", file.acq_data.canonicalize()?.display()),
                file_format: Some(ControlledVocabulary::MS.const_param_ident("Agilent MassHunter format", 1001509).into()),
                id_format: Some(
                    ControlledVocabulary::MS.const_param_ident("Agilent MassHunter nativeID format", 1001508).into(),
                ),
                ..Default::default()
            };
            sf.add_param(ControlledVocabulary::MS.param_val(1000569, "SHA-1", crate::io::utils::checksum_file(&p)?));
            source_files.push(sf);
        }
        let mut contents: Vec<Param> = Vec::new();
        if file.records.iter().any(|r| r.ms_level == 1) {
            contents.push(ControlledVocabulary::MS.const_param_ident("MS1 spectrum", 1000579).into());
        }
        if file.records.iter().any(|r| r.ms_level > 1) {
            contents.push(ControlledVocabulary::MS.const_param_ident("MSn spectrum", 1000580).into());
        }
        Ok(FileDescription::new(contents, source_files))
    }

    fn make_instrument(file: &AgilentFile) -> (Vec<Software>, InstrumentConfiguration) {
        let mut ic = InstrumentConfiguration { id: 0, ..Default::default() };
        let ms = |name: &'static str, acc: u32| -> Param { ControlledVocabulary::MS.const_param_ident(name, acc).into() };
        let analyzers: &[(&'static str, u32)] = match file.ms_device().map(|d| d.device_type) {
            Some(DEVICE_TOF) => &[("time-of-flight", 1000084)],
            Some(DEVICE_QTOF) => &[("quadrupole", 1000081), ("quadrupole", 1000081), ("time-of-flight", 1000084)],
            Some(DEVICE_QQQ) => &[("quadrupole", 1000081), ("quadrupole", 1000081), ("quadrupole", 1000081)],
            _ => &[],
        };
        for (order, (name, acc)) in (2u8..).zip(analyzers.iter()) {
            let mut c = Component { order, component_type: ComponentType::Analyzer, ..Default::default() };
            c.add_param(ms(name, *acc));
            ic.components.push(c);
        }
        if let Some(d) = file.ms_device() {
            ic.add_param(Param::new_key_value("instrument model name", d.model.clone()));
            if !d.serial.is_empty() {
                ic.add_param(ControlledVocabulary::MS.param_val(1000529, "instrument serial number", d.serial.clone()));
            }
        }
        let sw = Software::new("MassHunter".to_string(), String::new(), vec![ms("MassHunter Data Acquisition", 1000678)]);
        ic.software_reference = "MassHunter".to_string();
        (vec![sw], ic)
    }

    pub fn len(&self) -> usize {
        self.file.records.len()
    }

    pub fn is_empty(&self) -> bool {
        self.file.records.is_empty()
    }

    pub fn agilent(&self) -> &AgilentFile {
        &self.file
    }

    /// Whether peak (centroid) blocks are preferred over profile blocks
    /// when a scan has both. Scans with only one kind return that kind.
    pub fn get_centroiding(&self) -> bool {
        self.centroiding
    }

    pub fn set_centroiding(&mut self, value: bool) {
        self.centroiding = value;
    }

    pub fn get_spectrum(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
        match self.read_spectrum(index) {
            Ok(s) => Some(s),
            Err(e) => {
                log::error!("Failed to read Agilent scan at index {index}: {e}");
                None
            }
        }
    }

    fn read_spectrum(&mut self, index: usize) -> io::Result<MultiLayerSpectrum<C, D>> {
        let rec = self
            .file
            .records
            .get(index)
            .cloned()
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, format!("spectrum index {index} out of range")))?;
        let (profile, peak) = self.file.blocks(index);
        let (profile, peak) = (profile.cloned(), peak.cloned());
        let block = if self.centroiding { peak.clone().or(profile.clone()) } else { profile.clone().or(peak.clone()) };
        let centroid = block.is_some() && block.as_ref().map(|b| b.slot) == peak.as_ref().map(|b| b.slot) && peak.is_some();

        let mut spec = MultiLayerSpectrum::<C, D>::default();
        let desc = &mut spec.description;
        desc.index = index;
        desc.id = native_id(rec.scan_id);
        desc.ms_level = rec.ms_level;
        desc.polarity = match rec.ion_polarity {
            Some(0) => ScanPolarity::Positive,
            Some(1) => ScanPolarity::Negative,
            _ => ScanPolarity::Unknown,
        };
        desc.signal_continuity = if centroid { SignalContinuity::Centroid } else { SignalContinuity::Profile };
        let kind: Option<Param> = match rec.scan_type {
            SCAN_FULL if rec.ms_level == 1 => Some(ControlledVocabulary::MS.const_param_ident("MS1 spectrum", 1000579).into()),
            SCAN_SIM => Some(ControlledVocabulary::MS.const_param_ident("SIM spectrum", 1000582).into()),
            SCAN_MRM => Some(ControlledVocabulary::MS.const_param_ident("SRM spectrum", 1000583).into()),
            SCAN_PRODUCT_ION => Some(ControlledVocabulary::MS.const_param_ident("MSn spectrum", 1000580).into()),
            SCAN_NEUTRAL_LOSS => {
                Some(ControlledVocabulary::MS.const_param_ident("constant neutral loss spectrum", 1000326).into())
            }
            _ => None,
        };
        if let Some(k) = kind {
            desc.add_param(k);
        }
        let event = desc.acquisition.first_scan_mut().unwrap();
        event.start_time = rec.scan_time;
        event.instrument_configuration_id = 0;
        if let Some(dt) = rec.drift_time {
            event.add_param(
                ControlledVocabulary::MS
                    .param_val(1002476, "ion mobility drift time", dt)
                    .with_unit_t(&Unit::Millisecond),
            );
        }
        if let Some((lo, hi)) = rec.measured_mass_range {
            event.scan_windows.push(ScanWindow::new(lo as f32, hi as f32));
        }
        if rec.scan_type == SCAN_NEUTRAL_LOSS {
            if let Some(loss) = rec.mz_of_interest {
                event.add_param(ControlledVocabulary::MS.param_val(1000803, "analyzer scan offset", loss));
            }
        }
        if rec.ms_level > 1 {
            let mut prec = Precursor::default();
            let target = if rec.scan_type == SCAN_NEUTRAL_LOSS {
                // the precursor scan range: the product scan range shifted by
                // the neutral loss is not recorded, so report the scan range
                rec.measured_mass_range.map(|(lo, hi)| ((lo + hi) / 2.0, (hi - lo) / 2.0))
            } else {
                rec.mz_of_interest.map(|m| (m, 0.0))
            };
            if let Some((mz, half)) = target {
                let w = &mut prec.isolation_window;
                w.target = mz as f32;
                w.lower_bound = (mz - half) as f32;
                w.upper_bound = (mz + half) as f32;
                w.flags = IsolationWindowState::Complete;
                prec.add_ion(SelectedIon { mz, ..Default::default() });
            }
            prec.activation
                .methods_mut()
                .push(crate::meta::DissociationMethodTerm::BeamTypeCollisionInducedDissociation);
            if let Some(ce) = rec.collision_energy {
                prec.activation.energy = ce as f32;
            }
            desc.precursor.push(prec);
        }

        if !matches!(self.detail_level, DetailLevel::MetadataOnly) {
            let (mz, intensity) = match &block {
                Some(b) => self.file.decode(index, b)?,
                None => (Vec::new(), Vec::new()),
            };
            if centroid {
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

    fn trace(&self, base_peak: bool) -> Chromatogram {
        let times: Vec<f64> = self.file.records.iter().map(|r| r.scan_time).collect();
        let ints: Vec<f32> = self
            .file
            .records
            .iter()
            .map(|r| if base_peak { r.base_peak_value } else { r.tic } as f32)
            .collect();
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
        let mut desc = ChromatogramDescription {
            id: if base_peak { "BPC" } else { "TIC" }.to_string(),
            index: if base_peak { 1 } else { 0 },
            ms_level: None,
            ..Default::default()
        };
        desc.chromatogram_type =
            if base_peak { ChromatogramType::BasePeakChromatogram } else { ChromatogramType::TotalIonCurrentChromatogram };
        Chromatogram::new(desc, arrays)
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> Iterator for AgilentReaderType<C, D> {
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
    for AgilentReaderType<C, D>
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
    RandomAccessSpectrumIterator<C, D, MultiLayerSpectrum<C, D>> for AgilentReaderType<C, D>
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
        match self.file.records.iter().position(|r| r.scan_time >= time) {
            Some(i) => {
                self.index = i;
                Ok(self)
            }
            None => Err(SpectrumAccessError::SpectrumNotFound),
        }
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MSDataFileMetadata for AgilentReaderType<C, D> {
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
        self.file.path.file_name().and_then(|s| s.to_str())
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> ChromatogramSource for AgilentReaderType<C, D> {
    fn get_chromatogram_by_id(&mut self, id: &str) -> Option<Chromatogram> {
        match id {
            "TIC" => Some(self.trace(false)),
            "BPC" => Some(self.trace(true)),
            _ => None,
        }
    }

    fn get_chromatogram_by_index(&mut self, index: usize) -> Option<Chromatogram> {
        match index {
            0 => Some(self.trace(false)),
            1 => Some(self.trace(true)),
            _ => None,
        }
    }

    fn count_chromatograms(&self) -> usize {
        2
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MZFileReader<C, D, MultiLayerSpectrum<C, D>>
    for AgilentReaderType<C, D>
{
    fn construct_index_from_stream(&mut self) -> u64 {
        self.len() as u64
    }

    /// An Agilent `.d` dataset is a directory; it cannot be read from a
    /// single file handle.
    fn open_file(_source: File) -> io::Result<Self> {
        Err(io::Error::new(io::ErrorKind::Unsupported, "Agilent .d data is a directory; open it by path"))
    }

    fn open_path<P>(path: P) -> io::Result<Self>
    where
        P: Into<PathBuf> + Clone,
    {
        Self::new(path.into())
    }
}
