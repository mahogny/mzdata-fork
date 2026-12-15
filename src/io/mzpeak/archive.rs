use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufReader, Read, Seek, SeekFrom, Take};
use std::path::{Component, Path, PathBuf};

use arrow_array::RecordBatch;
use bytes::Bytes;
use parquet::arrow::arrow_reader::{
    ArrowReaderMetadata, ParquetRecordBatchReader, ParquetRecordBatchReaderBuilder,
};
use parquet::errors::{ParquetError, Result as ParquetResult};
use parquet::file::reader::{ChunkReader, Length};
use serde::Deserialize;
use serde_json::Value;
use zip::{CompressionMethod, ZipArchive};

use super::{invalid, INDEX};

#[derive(Deserialize)]
struct Index {
    files: Vec<Entry>,
    #[serde(default)]
    metadata: Value,
}

#[derive(Deserialize)]
struct Entry {
    name: String,
    entity_type: String,
    data_kind: String,
}

#[derive(Clone, Debug)]
struct Member {
    path: PathBuf,
    start: u64,
    len: u64,
}

impl Length for Member {
    fn len(&self) -> u64 {
        self.len
    }
}

impl ChunkReader for Member {
    type T = BufReader<Take<File>>;

    fn get_read(&self, start: u64) -> ParquetResult<Self::T> {
        if start > self.len {
            return Err(ParquetError::EOF(
                "Parquet read outside mzPeak member".into(),
            ));
        }
        let mut file = File::open(&self.path)?;
        file.seek(SeekFrom::Start(self.start + start))?;
        Ok(BufReader::new(file.take(self.len - start)))
    }

    fn get_bytes(&self, start: u64, length: usize) -> ParquetResult<Bytes> {
        if length as u64 > self.len.saturating_sub(start) {
            return Err(ParquetError::EOF(
                "Parquet range outside mzPeak member".into(),
            ));
        }
        let mut buffer = vec![0; length];
        self.get_read(start)?.read_exact(&mut buffer)?;
        Ok(buffer.into())
    }
}

pub(super) struct Archive {
    pub metadata: Value,
    members: BTreeMap<(String, String), Member>,
}

impl Archive {
    pub fn open(path: &Path) -> io::Result<Self> {
        let mut zip = if path.is_dir() {
            None
        } else {
            Some(ZipArchive::new(File::open(path)?).map_err(invalid)?)
        };
        let index: Index = match &mut zip {
            Some(zip) => serde_json::from_reader(zip.by_name(INDEX).map_err(invalid)?),
            None => serde_json::from_reader(BufReader::new(File::open(path.join(INDEX))?)),
        }
        .map_err(invalid)?;
        let mut members = BTreeMap::new();
        for entry in index.files {
            if !matches!(
                entry.entity_type.as_str(),
                "spectrum" | "chromatogram" | "wavelength_spectrum"
            ) {
                continue;
            }
            if Path::new(&entry.name)
                .components()
                .any(|c| !matches!(c, Component::Normal(_)))
            {
                return Err(invalid("invalid mzPeak member path"));
            }
            let member = if let Some(zip) = &mut zip {
                let file = zip.by_name(&entry.name).map_err(invalid)?;
                if file.compression() != CompressionMethod::Stored || file.encrypted() {
                    return Err(io::Error::new(
                        io::ErrorKind::Unsupported,
                        "mzPeak Parquet members must be stored uncompressed in ZIP",
                    ));
                }
                Member {
                    path: path.into(),
                    start: file
                        .data_start()
                        .ok_or_else(|| invalid("missing mzPeak ZIP member offset"))?,
                    len: file.size(),
                }
            } else {
                let full = path.join(&entry.name);
                Member {
                    start: 0,
                    len: full.metadata()?.len(),
                    path: full,
                }
            };
            let key = (entry.entity_type, entry.data_kind.replace(' ', "_"));
            if members.insert(key, member).is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    "multiple mzPeak files for one table",
                ));
            }
        }
        if !members.keys().any(|(_, facet)| facet == "metadata") {
            return Err(invalid("missing mzPeak spectrum or chromatogram metadata"));
        }
        Ok(Self {
            metadata: index.metadata,
            members,
        })
    }

    pub fn table(&self, entity: &str, facet: &str) -> io::Result<Option<Table>> {
        self.members
            .get(&(entity.into(), facet.into()))
            .map(|member| Table::new(member.clone()))
            .transpose()
    }
}

pub(super) struct Table {
    member: Member,
    pub metadata: ArrowReaderMetadata,
}

impl Table {
    fn new(member: Member) -> io::Result<Self> {
        let metadata = ArrowReaderMetadata::load(&member, Default::default()).map_err(invalid)?;
        Ok(Self { member, metadata })
    }

    pub fn batches(&self, groups: Option<Vec<usize>>) -> io::Result<ParquetRecordBatchReader> {
        let mut builder = ParquetRecordBatchReaderBuilder::new_with_metadata(
            self.member.clone(),
            self.metadata.clone(),
        );
        if let Some(groups) = groups {
            builder = builder.with_row_groups(groups);
        }
        builder.build().map_err(invalid)
    }

    pub fn visit(&self, mut visitor: impl FnMut(&RecordBatch) -> io::Result<()>) -> io::Result<()> {
        for batch in self.batches(None)? {
            visitor(&batch.map_err(invalid)?)?;
        }
        Ok(())
    }
}
