//! Asynchronous wrapper around [`ThermoNativeReaderType`]. Blocking file I/O
//! and decoding run on tokio's blocking thread pool.

use std::io;
use std::path::PathBuf;

use futures::stream;
use mzpeaks::{CentroidPeak, DeconvolutedPeak};

use super::reader::ThermoNativeReaderType as SyncReader;
use crate::{
    io::{
        traits::{AsyncRandomAccessSpectrumIterator, SpectrumStream},
        DetailLevel,
    },
    prelude::*,
    spectrum::MultiLayerSpectrum,
};

#[cfg(feature = "async")]
use crate::io::traits::AsyncMZFileReader;

/// An asynchronous Thermo RAW reader that does not depend on the .NET runtime.
pub struct ThermoNativeReaderType<
    C: CentroidLike + From<CentroidPeak> + Send = CentroidPeak,
    D: DeconvolutedCentroidLike + Send = DeconvolutedPeak,
> {
    inner: Option<SyncReader<C, D>>,
}

/// [`ThermoNativeReaderType`] with the default peak types.
pub type ThermoNativeReader = ThermoNativeReaderType<CentroidPeak, DeconvolutedPeak>;

impl<C: CentroidLike + From<CentroidPeak> + Send + 'static, D: DeconvolutedCentroidLike + Send + 'static>
    ThermoNativeReaderType<C, D>
{
    /// Wrap an already opened synchronous reader.
    pub fn from_sync(inner: SyncReader<C, D>) -> Self {
        Self { inner: Some(inner) }
    }

    /// Open a file by path. This computes the SHA-1 checksum of the file.
    pub async fn new<P: Into<PathBuf> + Send + 'static>(path: P) -> io::Result<Self> {
        Self::new_with_detail_level_and_centroiding(path, DetailLevel::Full, false).await
    }

    pub async fn new_with_detail_level_and_centroiding<P: Into<PathBuf> + Send + 'static>(
        path: P,
        detail_level: DetailLevel,
        centroiding: bool,
    ) -> io::Result<Self> {
        tokio::task::spawn_blocking(move || {
            SyncReader::new_with_detail_level_and_centroiding(path, detail_level, centroiding).map(Self::from_sync)
        })
        .await
        .map_err(io::Error::other)?
    }

    fn inner(&self) -> &SyncReader<C, D> {
        self.inner.as_ref().expect("reader used while an operation was in flight")
    }

    fn inner_mut(&mut self) -> &mut SyncReader<C, D> {
        self.inner.as_mut().expect("reader used while an operation was in flight")
    }

    /// Run `f` on the synchronous reader on the blocking thread pool.
    async fn with_inner<T: Send + 'static>(&mut self, f: impl FnOnce(&mut SyncReader<C, D>) -> T + Send + 'static) -> T {
        let mut inner = self.inner.take().expect("reader used while an operation was in flight");
        let (inner, out) = tokio::task::spawn_blocking(move || {
            let out = f(&mut inner);
            (inner, out)
        })
        .await
        .expect("blocking reader task panicked");
        self.inner = Some(inner);
        out
    }

    pub fn len(&self) -> usize {
        self.inner().len()
    }

    pub fn is_empty(&self) -> bool {
        self.inner().is_empty()
    }

    pub fn get_centroiding(&self) -> bool {
        self.inner().get_centroiding()
    }

    pub fn set_centroiding(&mut self, value: bool) {
        self.inner_mut().set_centroiding(value)
    }

    pub fn get_load_extended_spectrum_data(&self) -> bool {
        self.inner().get_load_extended_spectrum_data()
    }

    pub fn set_load_extended_spectrum_data(&mut self, value: bool) {
        self.inner_mut().set_load_extended_spectrum_data(value)
    }

    pub fn get_index(&self) -> &crate::io::OffsetIndex {
        self.inner().get_index()
    }

    pub fn as_stream(&mut self) -> impl SpectrumStream<C, D, MultiLayerSpectrum<C, D>> + '_ {
        Box::pin(stream::unfold(self, |reader| async {
            let spec = reader.read_next();
            spec.await.map(|val| (val, reader))
        }))
    }

    pub async fn read_next(&mut self) -> Option<MultiLayerSpectrum<C, D>> {
        self.with_inner(|r| r.read_next_spectrum()).await
    }

    pub async fn get_spectrum_by_id(&mut self, id: &str) -> Option<MultiLayerSpectrum<C, D>> {
        let id = id.to_string();
        self.with_inner(move |r| r.get_spectrum_by_id(&id)).await
    }

    pub async fn get_spectrum_by_index(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
        self.with_inner(move |r| r.get_spectrum_by_index(index)).await
    }

    pub async fn get_spectrum_by_time(&mut self, time: f64) -> Option<MultiLayerSpectrum<C, D>> {
        self.with_inner(move |r| r.get_spectrum_by_time(time)).await
    }
}

#[cfg(feature = "async")]
impl<C: CentroidLike + From<CentroidPeak> + Send + 'static, D: DeconvolutedCentroidLike + Send + 'static>
    AsyncMZFileReader<C, D, MultiLayerSpectrum<C, D>> for ThermoNativeReaderType<C, D>
{
    async fn construct_index_from_stream(&mut self) -> u64 {
        self.len() as u64
    }

    /// Reads from the open file handle; no checksum or file name is recorded.
    async fn open_file(source: tokio::fs::File) -> io::Result<Self> {
        let file = source.into_std().await;
        tokio::task::spawn_blocking(move || {
            <SyncReader<C, D> as MZFileReader<C, D, MultiLayerSpectrum<C, D>>>::open_file(file).map(Self::from_sync)
        })
        .await
        .map_err(io::Error::other)?
    }

    async fn open_path<P>(path: P) -> io::Result<Self>
    where
        P: Into<PathBuf>,
    {
        let path: PathBuf = path.into();
        Self::new(path).await
    }
}

impl<C: CentroidLike + From<CentroidPeak> + Send, D: DeconvolutedCentroidLike + Send> MSDataFileMetadata
    for ThermoNativeReaderType<C, D>
{
    crate::delegate_impl_metadata_trait!(expr, this => { this.inner.as_ref().unwrap() }, &mut => { this.inner.as_mut().unwrap() });
}

impl<C: CentroidLike + From<CentroidPeak> + Send + 'static, D: DeconvolutedCentroidLike + Send + 'static>
    AsyncSpectrumSource<C, D, MultiLayerSpectrum<C, D>> for ThermoNativeReaderType<C, D>
{
    fn reset(&mut self) -> impl std::future::Future<Output = ()> {
        self.inner_mut().reset();
        futures::future::ready(())
    }

    fn detail_level(&self) -> &DetailLevel {
        &self.inner().detail_level
    }

    fn set_detail_level(&mut self, detail_level: DetailLevel) {
        self.inner_mut().set_detail_level(detail_level)
    }

    fn get_spectrum_by_id(&mut self, id: &str) -> impl std::future::Future<Output = Option<MultiLayerSpectrum<C, D>>> {
        self.get_spectrum_by_id(id)
    }

    fn get_spectrum_by_index(&mut self, index: usize) -> impl std::future::Future<Output = Option<MultiLayerSpectrum<C, D>>> {
        self.get_spectrum_by_index(index)
    }

    fn get_index(&self) -> &crate::io::OffsetIndex {
        self.inner().get_index()
    }

    fn set_index(&mut self, index: crate::io::OffsetIndex) {
        self.inner_mut().set_index(index);
    }

    fn read_next(&mut self) -> impl std::future::Future<Output = Option<MultiLayerSpectrum<C, D>>> {
        self.read_next()
    }

    async fn get_spectrum_by_time(&mut self, time: f64) -> Option<MultiLayerSpectrum<C, D>> {
        self.get_spectrum_by_time(time).await
    }
}

impl<C: CentroidLike + From<CentroidPeak> + Send + Sync + 'static, D: DeconvolutedCentroidLike + Send + Sync + 'static>
    AsyncRandomAccessSpectrumIterator<C, D, MultiLayerSpectrum<C, D>> for ThermoNativeReaderType<C, D>
{
    async fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
        let id = id.to_string();
        self.with_inner(move |r| r.start_from_id(&id).err()).await.map_or(Ok(self), Err)
    }

    async fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError> {
        self.with_inner(move |r| r.start_from_index(index).err()).await.map_or(Ok(self), Err)
    }

    async fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
        self.with_inner(move |r| r.start_from_time(time).err()).await.map_or(Ok(self), Err)
    }
}

#[cfg(test)]
mod test {
    use super::*;

    #[tokio::test(flavor = "multi_thread", worker_threads = 4)]
    async fn test_read() -> io::Result<()> {
        let mut reader: ThermoNativeReader = ThermoNativeReaderType::new("./test/data/small.RAW").await?;
        let n = reader.len();
        let mut ms1 = 0;
        let mut msn = 0;
        while let Some(spec) = reader.read_next().await {
            if spec.ms_level() > 1 {
                msn += 1;
            } else {
                ms1 += 1;
            }
        }
        assert_eq!(n, ms1 + msn);
        assert_eq!(ms1, 14);

        // errors must leave the reader usable
        assert!(reader.start_from_index(10_000).await.is_err());
        reader.start_from_index(10).await.unwrap();
        let spec = reader.read_next().await.unwrap();
        assert_eq!(spec.index(), 10);

        let spec = reader.get_spectrum_by_id("controllerType=0 controllerNumber=1 scan=11").await.unwrap();
        assert_eq!(spec.peaks().len(), 941);
        Ok(())
    }

    #[cfg(feature = "async")]
    #[tokio::test(flavor = "multi_thread", worker_threads = 2)]
    async fn test_open_file() -> io::Result<()> {
        let f = tokio::fs::File::open("./test/data/small.RAW").await?;
        let mut reader = <ThermoNativeReader as AsyncMZFileReader<CentroidPeak, DeconvolutedPeak, MultiLayerSpectrum>>::open_file(f).await?;
        assert_eq!(reader.len(), 48);
        assert!(reader.get_spectrum_by_index(3).await.is_some());
        Ok(())
    }
}
