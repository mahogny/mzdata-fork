//! Little-endian primitive readers over byte slices, and a positioned cursor.

use std::io;

#[inline]
fn arr<const N: usize>(b: &[u8], o: usize) -> [u8; N] {
    b[o..o + N].try_into().unwrap()
}

#[inline]
pub fn rd_u8(b: &[u8], o: usize) -> u8 {
    b[o]
}
#[inline]
pub fn rd_i8(b: &[u8], o: usize) -> i8 {
    b[o] as i8
}
#[inline]
pub fn rd_u16(b: &[u8], o: usize) -> u16 {
    u16::from_le_bytes(arr(b, o))
}
#[inline]
pub fn rd_i16(b: &[u8], o: usize) -> i16 {
    i16::from_le_bytes(arr(b, o))
}
#[inline]
pub fn rd_u32(b: &[u8], o: usize) -> u32 {
    u32::from_le_bytes(arr(b, o))
}
#[inline]
pub fn rd_i32(b: &[u8], o: usize) -> i32 {
    i32::from_le_bytes(arr(b, o))
}
#[inline]
pub fn rd_u64(b: &[u8], o: usize) -> u64 {
    u64::from_le_bytes(arr(b, o))
}
#[inline]
pub fn rd_i64(b: &[u8], o: usize) -> i64 {
    i64::from_le_bytes(arr(b, o))
}
#[inline]
pub fn rd_f32(b: &[u8], o: usize) -> f32 {
    f32::from_le_bytes(arr(b, o))
}
#[inline]
pub fn rd_f64(b: &[u8], o: usize) -> f64 {
    f64::from_le_bytes(arr(b, o))
}
#[inline]
pub fn rd_bool(b: &[u8], o: usize, size: usize) -> bool {
    b[o..o + size].iter().any(|x| *x != 0)
}

/// Decode a fixed-size, NUL-terminated string field. `width` is 2 for
/// UTF-16LE (Unicode charset) and 1 for single-byte (Ansi charset).
pub fn rd_fixed_str(b: &[u8], o: usize, count: usize, width: usize) -> String {
    if width == 2 {
        let units: Vec<u16> = (0..count)
            .map(|i| rd_u16(b, o + 2 * i))
            .take_while(|c| *c != 0)
            .collect();
        String::from_utf16_lossy(&units)
    } else {
        b[o..o + count]
            .iter()
            .take_while(|c| **c != 0)
            .map(|c| *c as char)
            .collect()
    }
}

/// Random-access byte source. Implemented for in-memory buffers (also usable
/// from WASM) and for files.
pub trait ByteSource: Send + Sync {
    fn len(&self) -> u64;
    fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<()>;
    fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

impl ByteSource for Vec<u8> {
    fn len(&self) -> u64 {
        self.as_slice().len() as u64
    }
    fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<()> {
        let o = offset as usize;
        let end = o.checked_add(buf.len()).filter(|e| *e <= self.as_slice().len());
        match end {
            Some(end) => {
                buf.copy_from_slice(&self[o..end]);
                Ok(())
            }
            None => Err(io::Error::new(io::ErrorKind::UnexpectedEof, "read past end of buffer")),
        }
    }
}

#[cfg(not(target_arch = "wasm32"))]
pub struct FileSource {
    file: std::fs::File,
    len: u64,
}

#[cfg(not(target_arch = "wasm32"))]
impl FileSource {
    pub fn open(path: impl AsRef<std::path::Path>) -> io::Result<Self> {
        Self::from_file(std::fs::File::open(path)?)
    }

    /// Wrap an already open file.
    pub fn from_file(file: std::fs::File) -> io::Result<Self> {
        let len = file.metadata()?.len();
        Ok(Self { file, len })
    }
}

#[cfg(not(target_arch = "wasm32"))]
impl ByteSource for FileSource {
    fn len(&self) -> u64 {
        self.len
    }
    fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<()> {
        #[cfg(unix)]
        {
            use std::os::unix::fs::FileExt;
            self.file.read_exact_at(buf, offset)
        }
        #[cfg(windows)]
        {
            use std::os::windows::fs::FileExt;
            let mut done = 0;
            while done < buf.len() {
                let n = self.file.seek_read(&mut buf[done..], offset + done as u64)?;
                if n == 0 {
                    return Err(io::ErrorKind::UnexpectedEof.into());
                }
                done += n;
            }
            Ok(())
        }
    }
}

/// A positioned reader over a `ByteSource`, mirroring the sequential
/// "read and advance" style the format is laid out in.
pub struct Cursor<'a> {
    pub src: &'a dyn ByteSource,
    pub pos: u64,
}

impl<'a> Cursor<'a> {
    pub fn new(src: &'a dyn ByteSource, pos: u64) -> Self {
        Self { src, pos }
    }

    pub fn bytes(&mut self, n: usize) -> io::Result<Vec<u8>> {
        let mut buf = vec![0u8; n];
        self.src.read_at(self.pos, &mut buf)?;
        self.pos += n as u64;
        Ok(buf)
    }

    pub fn skip(&mut self, n: u64) {
        self.pos += n;
    }

    pub fn u8(&mut self) -> io::Result<u8> {
        Ok(self.bytes(1)?[0])
    }
    pub fn i16(&mut self) -> io::Result<i16> {
        Ok(rd_i16(&self.bytes(2)?, 0))
    }
    pub fn u16(&mut self) -> io::Result<u16> {
        Ok(rd_u16(&self.bytes(2)?, 0))
    }
    pub fn i32(&mut self) -> io::Result<i32> {
        Ok(rd_i32(&self.bytes(4)?, 0))
    }
    pub fn u32(&mut self) -> io::Result<u32> {
        Ok(rd_u32(&self.bytes(4)?, 0))
    }
    pub fn i64(&mut self) -> io::Result<i64> {
        Ok(rd_i64(&self.bytes(8)?, 0))
    }
    pub fn f32(&mut self) -> io::Result<f32> {
        Ok(rd_f32(&self.bytes(4)?, 0))
    }
    pub fn f64(&mut self) -> io::Result<f64> {
        Ok(rd_f64(&self.bytes(8)?, 0))
    }

    /// Length-prefixed (i32 count of UTF-16 code units) string, truncated at
    /// the first NUL.
    pub fn string(&mut self) -> io::Result<String> {
        let n = self.i32()?;
        if n <= 0 {
            return Ok(String::new());
        }
        let raw = self.bytes(n as usize * 2)?;
        let units: Vec<u16> = (0..n as usize)
            .map(|i| rd_u16(&raw, 2 * i))
            .take_while(|c| *c != 0)
            .collect();
        Ok(String::from_utf16_lossy(&units))
    }

    pub fn strings(&mut self) -> io::Result<Vec<String>> {
        let n = self.i32()?;
        (0..n.max(0)).map(|_| self.string()).collect()
    }

    /// Read a fixed-layout struct of `size` bytes and parse it.
    pub fn read_struct<T>(&mut self, size: usize, parse: impl FnOnce(&[u8]) -> T) -> io::Result<T> {
        let b = self.bytes(size)?;
        Ok(parse(&b))
    }
}
