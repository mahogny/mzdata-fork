//! Reader for Bruker TSF `.d` directories: `analysis.tsf` (SQLite metadata)
//! and `analysis.tsf_bin` (spectrum data).
//!
//! Each frame's `Frames.TimsId` is the byte offset of its block in
//! `analysis.tsf_bin`. A block starts with two little endian `u32`: the block
//! size including this 8 byte header, and the size of the first zstd frame.
//! The first zstd frame holds the line spectrum (`NumPeaks` fractional sample
//! indices as `f64`, then as many intensities as `f32`); the rest of the
//! block is a second zstd frame with the profile spectrum, one `u32` per
//! digitizer sample (`DigitizerNumSamples`) stored byte-shuffled: all least
//! significant bytes first, then all second bytes, and so on.
//!
//! Profile spectra are reported like ProteoWizard does with Bruker's SDK:
//! non-zero samples, the zero samples next to them, and the first and last
//! sample. Sample indices are converted to m/z with
//! [`super::calibration::MzCalibration`].

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::marker::PhantomData;
use std::path::{Path, PathBuf};

use mzpeaks::{peak_set::PeakSetVec, CentroidPeak, DeconvolutedPeak, MZ};
use rusqlite::{types::ValueRef, Connection, OpenFlags};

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

use super::calibration::MzCalibration;

const TSF_FILE: &str = "analysis.tsf";
const TSF_BIN_FILE: &str = "analysis.tsf_bin";

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

fn sql_err(e: rusqlite::Error) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("TSF metadata: {e}"))
}

fn as_f64(v: ValueRef<'_>) -> Option<f64> {
    match v {
        ValueRef::Integer(i) => Some(i as f64),
        ValueRef::Real(f) => Some(f),
        ValueRef::Text(t) => std::str::from_utf8(t).ok()?.trim().parse().ok(),
        _ => None,
    }
}

fn as_string(v: ValueRef<'_>) -> Option<String> {
    match v {
        ValueRef::Text(t) => Some(String::from_utf8_lossy(t).into_owned()),
        ValueRef::Integer(i) => Some(i.to_string()),
        ValueRef::Real(f) => Some(f.to_string()),
        _ => None,
    }
}

/// Whether `path` is a Bruker `.d` directory holding TSF data.
pub fn is_tsf<P: AsRef<Path>>(path: P) -> bool {
    let path = path.as_ref();
    path.is_dir() && path.join(TSF_FILE).is_file() && path.join(TSF_BIN_FILE).is_file()
}

/// A row of the `Frames` table.
#[derive(Debug, Clone)]
pub struct TsfFrame {
    pub id: i64,
    /// Seconds
    pub time: f64,
    pub polarity: ScanPolarity,
    pub scan_mode: i64,
    pub msms_type: i64,
    /// Byte offset of the frame's block in `analysis.tsf_bin`
    pub tims_id: u64,
    pub max_intensity: f64,
    pub summed_intensities: f64,
    pub num_peaks: usize,
    pub mz_calibration: i64,
    pub t1: f64,
    pub t2: f64,
}

/// A row of the `FrameMsMsInfo` table.
#[derive(Debug, Clone)]
pub struct TsfMsMsInfo {
    pub parent: Option<i64>,
    pub trigger_mass: f64,
    pub isolation_width: f64,
    pub precursor_charge: Option<i32>,
    pub collision_energy: Option<f64>,
}

/// The decoded contents of a TSF `.d` directory, without the mzdata spectrum
/// model.
pub struct TsfFile {
    pub path: PathBuf,
    pub global_metadata: HashMap<String, String>,
    pub calibrations: HashMap<i64, MzCalibration>,
    pub frames: Vec<TsfFrame>,
    pub msms_info: HashMap<i64, TsfMsMsInfo>,
    /// `MaldiFrameInfo`: frame id to (chip, spot name)
    pub maldi_spots: HashMap<i64, (i64, String)>,
    pub digitizer_samples: usize,
    pub has_line_spectra: bool,
    pub has_profile_spectra: bool,
    bin: File,
}

impl TsfFile {
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let path = path.as_ref().to_path_buf();
        let con = Connection::open_with_flags(path.join(TSF_FILE), OpenFlags::SQLITE_OPEN_READ_ONLY).map_err(sql_err)?;

        let mut global_metadata = HashMap::new();
        {
            let mut stmt = con.prepare("SELECT Key, Value FROM GlobalMetadata").map_err(sql_err)?;
            let mut rows = stmt.query([]).map_err(sql_err)?;
            while let Some(row) = rows.next().map_err(sql_err)? {
                let key = as_string(row.get_ref(0).map_err(sql_err)?).unwrap_or_default();
                let value = as_string(row.get_ref(1).map_err(sql_err)?).unwrap_or_default();
                global_metadata.insert(key, value);
            }
        }
        if global_metadata.get("SchemaType").map(|s| s.as_str()) != Some("TSF") {
            return Err(invalid(format!("{} is not a TSF file", path.display())));
        }
        let meta_num = |key: &str| global_metadata.get(key).and_then(|v| v.trim().parse::<f64>().ok());
        let digitizer_samples = meta_num("DigitizerNumSamples").unwrap_or(0.0) as usize;
        let has_line_spectra = meta_num("HasLineSpectra").unwrap_or(0.0) != 0.0;
        let has_profile_spectra = meta_num("HasProfileSpectra").unwrap_or(0.0) != 0.0 && digitizer_samples > 0;

        let mut calibrations = HashMap::new();
        {
            let mut stmt = con.prepare("SELECT * FROM MzCalibration").map_err(sql_err)?;
            let names: Vec<String> = stmt.column_names().iter().map(|s| s.to_string()).collect();
            let mut rows = stmt.query([]).map_err(sql_err)?;
            while let Some(row) = rows.next().map_err(sql_err)? {
                let get = |name: &str| {
                    let i = names.iter().position(|n| n == name)?;
                    as_f64(row.get_ref(i).ok()?)
                };
                let cal = MzCalibration::from_columns(get)?;
                calibrations.insert(cal.id, cal);
            }
        }

        let mut frames = Vec::new();
        {
            let mut stmt = con
                .prepare(
                    "SELECT Id, Time, Polarity, ScanMode, MsMsType, TimsId, MaxIntensity, SummedIntensities, \
                     NumPeaks, MzCalibration, T1, T2 FROM Frames ORDER BY Id",
                )
                .map_err(sql_err)?;
            let mut rows = stmt.query([]).map_err(sql_err)?;
            while let Some(row) = rows.next().map_err(sql_err)? {
                let num = |i: usize| row.get_ref(i).ok().and_then(as_f64);
                let req = |i: usize, name: &str| num(i).ok_or_else(|| invalid(format!("Frames.{name} missing")));
                let polarity = match row.get_ref(2).ok().and_then(as_string).as_deref() {
                    Some("+") => ScanPolarity::Positive,
                    Some("-") => ScanPolarity::Negative,
                    _ => ScanPolarity::Unknown,
                };
                frames.push(TsfFrame {
                    id: req(0, "Id")? as i64,
                    time: req(1, "Time")?,
                    polarity,
                    scan_mode: num(3).unwrap_or(0.0) as i64,
                    msms_type: num(4).unwrap_or(0.0) as i64,
                    tims_id: req(5, "TimsId")? as u64,
                    max_intensity: num(6).unwrap_or(0.0),
                    summed_intensities: num(7).unwrap_or(0.0),
                    num_peaks: req(8, "NumPeaks")? as usize,
                    mz_calibration: req(9, "MzCalibration")? as i64,
                    t1: req(10, "T1")?,
                    t2: req(11, "T2")?,
                });
            }
        }

        let mut msms_info = HashMap::new();
        if let Ok(mut stmt) = con.prepare(
            "SELECT Frame, Parent, TriggerMass, IsolationWidth, PrecursorCharge, CollisionEnergy FROM FrameMsMsInfo",
        ) {
            let mut rows = stmt.query([]).map_err(sql_err)?;
            while let Some(row) = rows.next().map_err(sql_err)? {
                let num = |i: usize| row.get_ref(i).ok().and_then(as_f64);
                let Some(frame) = num(0) else { continue };
                msms_info.insert(
                    frame as i64,
                    TsfMsMsInfo {
                        parent: num(1).map(|v| v as i64),
                        trigger_mass: num(2).unwrap_or(0.0),
                        isolation_width: num(3).unwrap_or(0.0),
                        precursor_charge: num(4).map(|v| v as i32),
                        collision_energy: num(5),
                    },
                );
            }
        }

        let mut maldi_spots = HashMap::new();
        if let Ok(mut stmt) = con.prepare("SELECT Frame, Chip, SpotName FROM MaldiFrameInfo") {
            let mut rows = stmt.query([]).map_err(sql_err)?;
            while let Some(row) = rows.next().map_err(sql_err)? {
                let Some(frame) = row.get_ref(0).ok().and_then(as_f64) else { continue };
                let chip = row.get_ref(1).ok().and_then(as_f64).unwrap_or(0.0) as i64;
                let spot = row.get_ref(2).ok().and_then(as_string).unwrap_or_default();
                maldi_spots.insert(frame as i64, (chip, spot));
            }
        }

        let bin = File::open(path.join(TSF_BIN_FILE))?;
        Ok(Self {
            path,
            global_metadata,
            calibrations,
            frames,
            msms_info,
            maldi_spots,
            digitizer_samples,
            has_line_spectra,
            has_profile_spectra,
            bin,
        })
    }

    fn read_block(&mut self, frame: &TsfFrame) -> io::Result<(Vec<u8>, usize)> {
        let mut header = [0u8; 8];
        self.bin.seek(SeekFrom::Start(frame.tims_id))?;
        self.bin.read_exact(&mut header)?;
        let size = u32::from_le_bytes(header[0..4].try_into().unwrap()) as usize;
        let line_size = u32::from_le_bytes(header[4..8].try_into().unwrap()) as usize;
        if size < 8 + line_size {
            return Err(invalid(format!("frame {}: block size {size} below line data size {line_size}", frame.id)));
        }
        let mut block = vec![0u8; size - 8];
        self.bin.read_exact(&mut block)?;
        Ok((block, line_size))
    }

    /// The frame's calibration.
    pub fn calibration(&self, frame: &TsfFrame) -> io::Result<&MzCalibration> {
        self.calibrations
            .get(&frame.mz_calibration)
            .ok_or_else(|| invalid(format!("frame {}: m/z calibration {} not found", frame.id, frame.mz_calibration)))
    }

    /// The line spectrum (centroids) of the frame at position `i` of
    /// [`Self::frames`]: (m/z, intensity).
    pub fn line_spectrum(&mut self, i: usize) -> io::Result<(Vec<f64>, Vec<f32>)> {
        let frame = self.frames[i].clone();
        let n = frame.num_peaks;
        if n == 0 {
            return Ok((Vec::new(), Vec::new()));
        }
        let (block, line_size) = self.read_block(&frame)?;
        let raw = zstd::bulk::decompress(&block[..line_size], 12 * n)?;
        if raw.len() != 12 * n {
            return Err(invalid(format!("frame {}: line data of {} bytes for {n} peaks", frame.id, raw.len())));
        }
        let conv = self.calibration(&frame)?.for_frame(frame.t1, frame.t2);
        let mz = raw[..8 * n]
            .as_chunks::<8>()
            .0
            .iter()
            .map(|b| conv.index_to_mz(f64::from_le_bytes(*b)))
            .collect();
        let intensity = raw[8 * n..].as_chunks::<4>().0.iter().map(|b| f32::from_le_bytes(*b)).collect();
        Ok((mz, intensity))
    }

    /// The profile spectrum of the frame at position `i` of [`Self::frames`]:
    /// (m/z, intensity), with zero runs reduced to their end points.
    pub fn profile_spectrum(&mut self, i: usize) -> io::Result<(Vec<f64>, Vec<f32>)> {
        let frame = self.frames[i].clone();
        let n = self.digitizer_samples;
        let (block, line_size) = self.read_block(&frame)?;
        if block.len() == line_size || n == 0 {
            return Ok((Vec::new(), Vec::new()));
        }
        let raw = zstd::bulk::decompress(&block[line_size..], 4 * n)?;
        if raw.len() != 4 * n {
            return Err(invalid(format!("frame {}: profile data of {} bytes for {n} samples", frame.id, raw.len())));
        }
        let sample = |k: usize| {
            u32::from_le_bytes([raw[k], raw[n + k], raw[2 * n + k], raw[3 * n + k]])
        };
        let conv = self.calibration(&frame)?.for_frame(frame.t1, frame.t2);
        let mut mz = Vec::new();
        let mut intensity = Vec::new();
        let mut prev = 0u32;
        let mut cur = sample(0);
        for k in 0..n {
            let next = if k + 1 < n { sample(k + 1) } else { 0 };
            if cur != 0 || prev != 0 || next != 0 || k == 0 || k + 1 == n {
                mz.push(conv.index_to_mz(k as f64));
                intensity.push(cur as f32);
            }
            prev = cur;
            cur = next;
        }
        Ok((mz, intensity))
    }
}

/// A Bruker TSF reader.
pub struct TsfReaderType<C: CentroidLike + From<CentroidPeak> = CentroidPeak, D: DeconvolutedCentroidLike = DeconvolutedPeak> {
    pub detail_level: DetailLevel,
    file: TsfFile,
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

/// [`TsfReaderType`] with the default peak types.
pub type TsfReader = TsfReaderType<CentroidPeak, DeconvolutedPeak>;

fn native_id(frame_id: i64) -> String {
    format!("frame={frame_id}")
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> TsfReaderType<C, D> {
    /// Open a `.d` directory. Computes the SHA-1 checksums of the two files
    /// for the file description.
    pub fn new<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let file = TsfFile::open(path)?;
        let mut spectrum_index = OffsetIndex::new("spectrum".to_string());
        for (i, f) in file.frames.iter().enumerate() {
            spectrum_index.insert(native_id(f.id), i as u64);
        }
        let file_description = Self::make_file_description(&file)?;
        let (sw, ic) = Self::make_instrument(&file);
        let gm = &file.global_metadata;
        let ms_run = MassSpectrometryRun {
            id: file.path.file_stem().map(|s| s.to_string_lossy().to_string()),
            default_instrument_id: Some(0),
            default_source_file_id: Some(TSF_FILE.to_string()),
            start_time: gm.get("AcquisitionDateTime").and_then(|s| s.parse::<jiff::Timestamp>().ok()),
            ..Default::default()
        };
        let samples = gm
            .get("SampleName")
            .map(|s| vec![Sample::new(s.clone(), Some(s.clone()), Vec::new())])
            .unwrap_or_default();
        let centroiding = !file.has_profile_spectra;
        Ok(Self {
            detail_level: DetailLevel::Full,
            file,
            index: 0,
            centroiding,
            spectrum_index,
            file_description,
            instrument_configurations: HashMap::from([(0, ic)]),
            softwares: sw,
            samples,
            data_processings: Vec::new(),
            ms_run,
            _c: PhantomData,
            _d: PhantomData,
        })
    }

    fn make_file_description(file: &TsfFile) -> io::Result<FileDescription> {
        let mut source_files = Vec::new();
        for name in [TSF_FILE, TSF_BIN_FILE] {
            let p = file.path.join(name);
            let mut sf = SourceFile {
                id: name.to_string(),
                name: name.to_string(),
                location: format!("file://{}", file.path.canonicalize()?.display()),
                file_format: Some(ControlledVocabulary::MS.const_param_ident("Bruker TSF format", 1003282).into()),
                id_format: Some(ControlledVocabulary::MS.const_param_ident("Bruker TSF nativeID format", 1003283).into()),
                ..Default::default()
            };
            sf.add_param(ControlledVocabulary::MS.param_val(1000569, "SHA-1", crate::io::utils::checksum_file(&p)?));
            source_files.push(sf);
        }
        let mut contents = Vec::new();
        if file.frames.iter().any(|f| f.msms_type == 0) {
            contents.push(ControlledVocabulary::MS.const_param_ident("MS1 spectrum", 1000579).into());
        }
        if file.frames.iter().any(|f| f.msms_type != 0) {
            contents.push(ControlledVocabulary::MS.const_param_ident("MSn spectrum", 1000580).into());
        }
        Ok(FileDescription::new(contents, source_files))
    }

    fn make_instrument(file: &TsfFile) -> (Vec<Software>, InstrumentConfiguration) {
        let gm = &file.global_metadata;
        let mut ic = InstrumentConfiguration { id: 0, ..Default::default() };
        let ms = |name: &'static str, acc: u32| -> Param { ControlledVocabulary::MS.const_param_ident(name, acc).into() };
        let mut source = Component { order: 1, component_type: ComponentType::IonSource, ..Default::default() };
        // MALDI frames make the source MALDI regardless of the recorded
        // source type, as in ProteoWizard's output.
        if !file.maldi_spots.is_empty() {
            source.add_param(ms("matrix-assisted laser desorption ionization", 1000075));
        } else {
            match gm.get("InstrumentSourceType").and_then(|v| v.trim().parse::<u32>().ok()) {
                Some(1) | Some(8) | Some(10) | Some(18) => {
                    source.add_param(ms("electrospray ionization", 1000073));
                    source.add_param(ms("electrospray inlet", 1000057));
                }
                Some(3) | Some(4) | Some(9) | Some(11) => {
                    source.add_param(ms("nanoelectrospray", 1000398));
                    source.add_param(ms("nanospray inlet", 1000485));
                }
                Some(2) | Some(17) | Some(19) => source.add_param(ms("atmospheric pressure chemical ionization", 1000070)),
                Some(5) => source.add_param(ms("atmospheric pressure photoionization", 1000382)),
                Some(6) => source.add_param(ms("atmospheric pressure matrix-assisted laser desorption ionization", 1000239)),
                Some(7) => source.add_param(ms("matrix-assisted laser desorption ionization", 1000075)),
                Some(16) => source.add_param(ms("electron ionization", 1000389)),
                _ => {}
            }
        }
        ic.components.push(source);
        for (order, (name, acc)) in [("quadrupole", 1000081u32), ("time-of-flight", 1000084)].into_iter().enumerate() {
            let mut c = Component { order: order as u8 + 2, component_type: ComponentType::Analyzer, ..Default::default() };
            c.add_param(ms(name, acc));
            ic.components.push(c);
        }
        for (order, (name, acc)) in [("microchannel plate detector", 1000114u32), ("photomultiplier", 1000116)]
            .into_iter()
            .enumerate()
        {
            let mut c = Component { order: order as u8 + 4, component_type: ComponentType::Detector, ..Default::default() };
            c.add_param(ms(name, acc));
            ic.components.push(c);
        }
        if gm.get("InstrumentFamily").map(|s| s.trim()) == Some("9") {
            ic.add_param(ms("Bruker Daltonics timsTOF series", 1003123));
        }
        if let Some(name) = gm.get("InstrumentName") {
            ic.add_param(Param::new_key_value("instrument model name", name.clone()));
        }
        if let Some(serial) = gm.get("InstrumentSerialNumber") {
            ic.add_param(ControlledVocabulary::MS.param_val(1000529, "instrument serial number", serial.clone()));
        }
        let version = gm.get("AcquisitionSoftwareVersion").cloned().unwrap_or_default();
        let mut sw = Software::new("ACQ_SW".to_string(), version, Vec::new());
        sw.add_param(Param::new_key_value(
            "software name",
            gm.get("AcquisitionSoftware").cloned().unwrap_or_else(|| "unknown".to_string()),
        ));
        ic.software_reference = "ACQ_SW".to_string();
        (vec![sw], ic)
    }

    pub fn len(&self) -> usize {
        self.file.frames.len()
    }

    pub fn is_empty(&self) -> bool {
        self.file.frames.is_empty()
    }

    /// The underlying decoder.
    pub fn tsf(&self) -> &TsfFile {
        &self.file
    }

    /// Whether the line spectra (the acquisition software's centroids) are
    /// returned instead of profile spectra. Always true for files without
    /// profile spectra.
    pub fn get_centroiding(&self) -> bool {
        self.centroiding
    }

    pub fn set_centroiding(&mut self, value: bool) {
        self.centroiding = value || !self.file.has_profile_spectra;
    }

    pub fn get_spectrum(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
        match self.read_spectrum(index) {
            Ok(s) => Some(s),
            Err(e) => {
                log::error!("Failed to read TSF frame at index {index}: {e}");
                None
            }
        }
    }

    fn read_spectrum(&mut self, index: usize) -> io::Result<MultiLayerSpectrum<C, D>> {
        let frame = self
            .file
            .frames
            .get(index)
            .cloned()
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, format!("spectrum index {index} out of range")))?;
        let mut spec = MultiLayerSpectrum::<C, D>::default();
        let desc = &mut spec.description;
        desc.index = index;
        desc.id = native_id(frame.id);
        desc.ms_level = if frame.msms_type == 0 { 1 } else { 2 };
        desc.polarity = frame.polarity;
        desc.signal_continuity =
            if self.centroiding { SignalContinuity::Centroid } else { SignalContinuity::Profile };
        if let Some((chip, spot)) = self.file.maldi_spots.get(&frame.id) {
            desc.add_param(Param::new_key_value("MALDI spot", format!("chip={chip} spot={spot}")));
        }
        let event = desc.acquisition.first_scan_mut().unwrap();
        event.start_time = frame.time / 60.0;
        event.instrument_configuration_id = 0;
        let gm = &self.file.global_metadata;
        let range = |k: &str| gm.get(k).and_then(|v| v.trim().parse::<f32>().ok());
        if let (Some(lo), Some(hi)) = (range("MzAcqRangeLower"), range("MzAcqRangeUpper")) {
            event.scan_windows.push(ScanWindow::new(lo, hi));
        }
        if let Some(info) = self.file.msms_info.get(&frame.id) {
            let mut prec = Precursor::default();
            let w = &mut prec.isolation_window;
            w.target = info.trigger_mass as f32;
            w.lower_bound = (info.trigger_mass - info.isolation_width / 2.0) as f32;
            w.upper_bound = (info.trigger_mass + info.isolation_width / 2.0) as f32;
            *w.unit_mut() = Unit::MZ;
            w.flags = IsolationWindowState::Complete;
            prec.add_ion(SelectedIon { mz: info.trigger_mass, charge: info.precursor_charge, ..Default::default() });
            prec.activation.methods_mut().push(crate::meta::DissociationMethodTerm::CollisionInducedDissociation);
            if let Some(ce) = info.collision_energy {
                // stored with the sign of the polarity
                prec.activation.energy = ce.abs() as f32;
            }
            prec.precursor_id = info.parent.map(native_id);
            desc.precursor.push(prec);
        }

        if !matches!(self.detail_level, DetailLevel::MetadataOnly) {
            let (mz, intensity) =
                if self.centroiding { self.file.line_spectrum(index)? } else { self.file.profile_spectrum(index)? };
            if self.centroiding {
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
        let times: Vec<f64> = self.file.frames.iter().map(|f| f.time / 60.0).collect();
        let ints: Vec<f32> = self
            .file
            .frames
            .iter()
            .map(|f| if base_peak { f.max_intensity } else { f.summed_intensities } as f32)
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

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> Iterator for TsfReaderType<C, D> {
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
    for TsfReaderType<C, D>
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
    RandomAccessSpectrumIterator<C, D, MultiLayerSpectrum<C, D>> for TsfReaderType<C, D>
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
        match self.file.frames.iter().position(|f| f.time / 60.0 >= time) {
            Some(i) => {
                self.index = i;
                Ok(self)
            }
            None => Err(SpectrumAccessError::SpectrumNotFound),
        }
    }
}

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> MSDataFileMetadata for TsfReaderType<C, D> {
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

impl<C: CentroidLike + From<CentroidPeak>, D: DeconvolutedCentroidLike> ChromatogramSource for TsfReaderType<C, D> {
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
    for TsfReaderType<C, D>
{
    fn construct_index_from_stream(&mut self) -> u64 {
        self.len() as u64
    }

    /// A TSF dataset is a directory of two files; it cannot be read from a
    /// single file handle.
    fn open_file(_source: File) -> io::Result<Self> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "Bruker TSF data is a directory; open it by path",
        ))
    }

    fn open_path<P>(path: P) -> io::Result<Self>
    where
        P: Into<PathBuf> + Clone,
    {
        Self::new(path.into())
    }
}

