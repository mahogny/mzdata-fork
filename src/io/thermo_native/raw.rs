//! High level access to a Thermo RAW file: devices, scans and peak data.

use std::io;
use std::sync::Arc;

use super::bytes::ByteSource;
use super::device::{Device, ScanEvent, ScanIndexEntry};
use super::file::{DeviceType, RawFilePreamble};
use super::packets::{self, AdvancedPacket, LabelPeak, Points};

/// One labelled trailer extra value of a scan.
#[derive(Debug, Clone)]
pub struct TrailerValue {
    /// Label with the trailing colon removed.
    pub label: String,
    pub value: super::device::GenericValue,
    /// Display text, formatted with the descriptor's precision.
    pub text: String,
}

#[derive(Clone)]
pub struct RawFile {
    pub src: Arc<dyn ByteSource>,
    pub preamble: RawFilePreamble,
    pub devices: Vec<Device>,
    ms_device: Option<usize>,
}

impl RawFile {
    pub fn open(src: Arc<dyn ByteSource>) -> io::Result<Self> {
        let preamble = RawFilePreamble::load(src.as_ref())?;
        let mut devices = Vec::new();
        for c in &preamble.info.controllers {
            devices.push(Device::load(src.as_ref(), c, preamble.revision)?);
        }
        let ms_device = devices.iter().position(|d| d.controller.device_type == DeviceType::Ms);
        Ok(Self {
            src,
            preamble,
            devices,
            ms_device,
        })
    }

    #[cfg(not(target_arch = "wasm32"))]
    pub fn open_path(path: impl AsRef<std::path::Path>) -> io::Result<Self> {
        Self::open(Arc::new(super::bytes::FileSource::open(path)?))
    }

    pub fn ms(&self) -> Option<&Device> {
        self.ms_device.map(|i| &self.devices[i])
    }

    fn ms_required(&self) -> io::Result<&Device> {
        self.ms().ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, "no mass spectrometer device"))
    }

    pub fn first_scan(&self) -> i32 {
        self.ms().map(|d| d.run_header.s.first_spectrum).unwrap_or(1)
    }

    pub fn last_scan(&self) -> i32 {
        self.ms().map(|d| d.run_header.s.last_spectrum).unwrap_or(0)
    }

    pub fn num_scans(&self) -> usize {
        self.ms().map(|d| d.run_header.num_spectra()).unwrap_or(0)
    }

    pub fn scan_index(&self, scan: i32) -> io::Result<&ScanIndexEntry> {
        let d = self.ms_required()?;
        let i = scan - d.run_header.s.first_spectrum;
        d.ms.as_ref()
            .and_then(|m| m.scan_index.get(i.max(0) as usize).filter(|_| i >= 0))
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, format!("scan {scan} out of range")))
    }

    /// The scan event describing `scan`: the template event of its segment,
    /// or the per-scan trailer event for custom or data-dependent scans.
    pub fn scan_event(&self, scan: i32) -> io::Result<ScanEvent> {
        let d = self.ms_required()?;
        let ms = d.ms.as_ref().unwrap();
        let idx = self.scan_index(scan)?;
        let trailer = |off: i32| {
            ms.trailer_scan_events
                .get(off.max(0) as usize)
                .cloned()
                .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, format!("no trailer scan event for scan {scan}")))
        };
        if idx.scan_type_index != -1 {
            let ev = ms
                .segments
                .get(idx.segment())
                .and_then(|s| s.get(idx.event()))
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, format!("bad scan event index for scan {scan}")))?;
            // IsDependent: 0 = No, 1 = Yes.
            let dependent = ev.info.dependent_data == 1;
            if !(ev.info.is_custom != 0 || dependent) {
                return Ok(ev.clone());
            }
            let mut e = trailer(idx.trailer_offset)?;
            if dependent {
                e.info.dependent_data = 1;
            }
            return Ok(e);
        }
        trailer(idx.trailer_offset)
    }

    fn packet_offset(&self, idx: &ScanIndexEntry) -> io::Result<u64> {
        let d = self.ms_required()?;
        Ok((d.run_header.s.packet_pos + idx.data_offset) as u64)
    }

    /// Read the advanced packet of a scan, if it uses one of the advanced
    /// layouts (linear trap / FT).
    pub fn advanced_packet(&self, scan: i32) -> io::Result<Option<AdvancedPacket>> {
        let idx = self.scan_index(scan)?;
        match idx.packet_layout() {
            packets::LINEAR_TRAP_CENTROID..=packets::FT_PROFILE => {
                Ok(Some(AdvancedPacket::read(self.src.as_ref(), self.packet_offset(idx)?)?))
            }
            _ => Ok(None),
        }
    }

    /// Peak data as the "segmented scan": profile points for profile scans,
    /// centroids for centroid scans. Reference and exception peaks included.
    pub fn scan_points(&self, scan: i32) -> io::Result<Points> {
        let idx = self.scan_index(scan)?.clone();
        let layout = idx.packet_layout();
        if super::legacy::supported(layout) {
            let d = self.ms_required()?;
            let calibrators = if layout == super::legacy::STANDARD_ACCURACY {
                self.scan_event(scan)?.mass_calibrators.clone()
            } else {
                Vec::new()
            };
            return super::legacy::decode(
                self.src.as_ref(),
                layout,
                d.run_header.s.packet_pos as u64,
                idx.data_offset as u64,
                idx.number_packets.max(0) as usize,
                self.preamble.revision,
                &calibrators,
            );
        }
        let pkt = match self.advanced_packet(scan)? {
            Some(p) => p,
            None => {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    format!("packet layout {layout} not supported yet (scan {scan})"),
                ))
            }
        };
        match layout {
            packets::LINEAR_TRAP_CENTROID | packets::FT_CENTROID => Ok(pkt.centroid_points()),
            packets::LINEAR_TRAP_PROFILE => Ok(pkt.linear_trap_profile(true)),
            packets::FT_PROFILE => {
                let ev = self.scan_event(scan)?;
                pkt.ft_profile(&ev.mass_calibrators)
            }
            _ => unreachable!(),
        }
    }

    /// The run's centroiding tolerance (run header tolerance unit and mass
    /// resolution).
    pub fn centroid_parameters(&self) -> io::Result<super::centroid::CentroidParameters> {
        let d = self.ms_required()?;
        Ok(super::centroid::CentroidParameters {
            unit: super::centroid::ToleranceUnit::from_code(d.run_header.s.tolerance_unit),
            resolution: d.run_header.s.mass_resolution,
        })
    }

    /// Centroids computed from the profile of a profile scan, as Thermo's
    /// library computes them; `None` for scans that are not profile scans.
    pub fn computed_centroids(&self, scan: i32) -> io::Result<Option<(Vec<f64>, Vec<f64>)>> {
        let packet_type = self.scan_index(scan)?.packet_type;
        if !super::centroid::is_profile_packet_type(packet_type) {
            return Ok(None);
        }
        let params = self.centroid_parameters()?;
        let pts = self.scan_points(scan)?;
        let lows: Vec<f64> = match self.advanced_packet(scan)? {
            Some(p) if p.segment_ranges.len() == pts.segment_lengths.len() => {
                p.segment_ranges.iter().map(|r| r.0 as f64).collect()
            }
            _ => Vec::new(),
        };
        super::centroid::centroid_profile(&pts.mz, &pts.intensity, &pts.segment_lengths, &lows, &params)
            .map(Some)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("scan {scan}: {e}")))
    }

    /// Centroid ("label") peaks; for profile FT scans these are the
    /// instrument-computed centroids stored alongside the profile.
    pub fn label_peaks(&self, scan: i32) -> io::Result<Vec<LabelPeak>> {
        Ok(self.advanced_packet(scan)?.map(|p| p.label_peaks()).unwrap_or_default())
    }

    /// Whether the scan holds centroided data. The upper word of the packet
    /// type overrides the per-layout default when set.
    pub fn is_centroid_scan(&self, scan: i32) -> io::Result<bool> {
        let idx = self.scan_index(scan)?;
        Ok(match idx.high_packet_type_word() {
            0 => matches!(idx.packet_layout(), 1 | 2 | 4 | 5 | 6 | 12 | 13 | 15 | 17 | 18 | 20 | 24),
            1 => true,
            _ => false,
        })
    }

    /// The embedded instrument method, if the file has one.
    pub fn instrument_method(&self) -> io::Result<Option<super::method::InstrumentMethod>> {
        if !self.preamble.info.info.is_exp_method_present {
            return Ok(None);
        }
        super::method::InstrumentMethod::load(self.src.as_ref(), self.preamble.end_offset).map(Some)
    }

    /// Number of decimals for masses in filter strings, from the run header
    /// (2 when the header does not record it).
    pub fn filter_mass_precision(&self) -> usize {
        match self.ms().map(|d| d.run_header.s.filter_mass_precision) {
            Some(p) if p > 0 => p as usize,
            _ => 2,
        }
    }

    /// The Thermo filter string of a scan.
    pub fn filter_string(&self, scan: i32) -> io::Result<String> {
        let ev = self.scan_event(scan)?;
        Ok(super::filter::filter_string(&ev, self.filter_mass_precision()))
    }

    /// Trailer extra values for a scan.
    pub fn trailer_extra(&self, scan: i32) -> io::Result<Vec<TrailerValue>> {
        let d = self.ms_required()?;
        let ms = d.ms.as_ref().unwrap();
        let i = (scan - d.run_header.s.first_spectrum) as usize;
        if i >= ms.trailer_extra.count {
            return Ok(Vec::new());
        }
        let vals = ms.trailer_extra.record(self.src.as_ref(), i)?;
        Ok(ms
            .trailer_extra
            .descriptors
            .items
            .iter()
            .zip(vals)
            .map(|(d, v)| TrailerValue {
                label: d.label.trim_end_matches(':').to_string(),
                text: d.format_value(&v),
                value: v,
            })
            .collect())
    }
}
