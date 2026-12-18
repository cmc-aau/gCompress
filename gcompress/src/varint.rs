//! Minimal binary serialisation helpers (LEB128 varints, length-prefixed bytes).
//! Used for the pack directory and the catalogue so the on-disk format is explicit.

use anyhow::{bail, Result};

#[derive(Default)]
pub struct Writer {
    pub buf: Vec<u8>,
}

impl Writer {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn u8(&mut self, v: u8) {
        self.buf.push(v);
    }
    pub fn uvar(&mut self, mut v: u64) {
        while v >= 0x80 {
            self.buf.push((v as u8) | 0x80);
            v >>= 7;
        }
        self.buf.push(v as u8);
    }
    pub fn u64le(&mut self, v: u64) {
        self.buf.extend_from_slice(&v.to_le_bytes());
    }
    pub fn fixed(&mut self, b: &[u8]) {
        self.buf.extend_from_slice(b);
    }
    pub fn bytes(&mut self, b: &[u8]) {
        self.uvar(b.len() as u64);
        self.buf.extend_from_slice(b);
    }
    pub fn str(&mut self, s: &str) {
        self.bytes(s.as_bytes());
    }
}

pub struct Reader<'a> {
    data: &'a [u8],
    pos: usize,
}

impl<'a> Reader<'a> {
    pub fn new(data: &'a [u8]) -> Self {
        Reader { data, pos: 0 }
    }
    pub fn pos(&self) -> usize {
        self.pos
    }
    pub fn is_empty(&self) -> bool {
        self.pos >= self.data.len()
    }
    /// Bytes not yet read.
    pub fn remaining(&self) -> usize {
        self.data.len() - self.pos
    }
    pub fn u8(&mut self) -> Result<u8> {
        match self.data.get(self.pos) {
            Some(&b) => {
                self.pos += 1;
                Ok(b)
            }
            None => bail!("unexpected end of data"),
        }
    }
    pub fn uvar(&mut self) -> Result<u64> {
        let mut v: u64 = 0;
        let mut shift = 0;
        loop {
            let b = self.u8()?;
            // the tenth byte holds bit 63 only
            if shift > 63 || (shift == 63 && b & 0x7e != 0) {
                bail!("varint overflow");
            }
            v |= ((b & 0x7f) as u64) << shift;
            if b & 0x80 == 0 {
                return Ok(v);
            }
            shift += 7;
        }
    }
    pub fn u64le(&mut self) -> Result<u64> {
        let b = self.fixed(8)?;
        Ok(u64::from_le_bytes(b.try_into().unwrap()))
    }
    /// A varint that must fit 32 bits.
    pub fn u32(&mut self) -> Result<u32> {
        match u32::try_from(self.uvar()?) {
            Ok(v) => Ok(v),
            Err(_) => bail!("value does not fit 32 bits"),
        }
    }
    /// A varint count of items that follow, each at least `min_bytes` long. A count the
    /// remaining data cannot hold is an error, so the result is safe to allocate for.
    pub fn count(&mut self, min_bytes: usize) -> Result<usize> {
        let n = self.uvar()?;
        if n > (self.remaining() / min_bytes.max(1)) as u64 {
            bail!("count of {n} exceeds the data that follows");
        }
        Ok(n as usize)
    }
    pub fn fixed(&mut self, n: usize) -> Result<&'a [u8]> {
        if n > self.remaining() {
            bail!("unexpected end of data");
        }
        let s = &self.data[self.pos..self.pos + n];
        self.pos += n;
        Ok(s)
    }
    pub fn bytes(&mut self) -> Result<&'a [u8]> {
        let n = self.count(1)?;
        self.fixed(n)
    }
    pub fn str(&mut self) -> Result<String> {
        Ok(String::from_utf8(self.bytes()?.to_vec())?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip() {
        let mut w = Writer::new();
        for v in [0u64, 1, 127, 128, 300, u32::MAX as u64, u64::MAX] {
            w.uvar(v);
        }
        w.str("héllo");
        w.u64le(42);
        let mut r = Reader::new(&w.buf);
        for v in [0u64, 1, 127, 128, 300, u32::MAX as u64, u64::MAX] {
            assert_eq!(r.uvar().unwrap(), v);
        }
        assert_eq!(r.str().unwrap(), "héllo");
        assert_eq!(r.u64le().unwrap(), 42);
        assert!(r.is_empty());
        assert!(r.u8().is_err());
    }

    #[test]
    fn rejects_bad_lengths() {
        // ten bytes with more than 64 bits of payload, and eleven bytes
        assert!(Reader::new(&[0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0x03]).uvar().is_err());
        assert!(Reader::new(&[0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x01]).uvar().is_err());
        let mut w = Writer::new();
        w.uvar(u64::MAX - 2); // a length that would wrap `pos + n`
        w.fixed(b"abc");
        assert!(Reader::new(&w.buf).bytes().is_err());
        assert!(Reader::new(&w.buf).fixed(usize::MAX).is_err());
        let mut w = Writer::new();
        w.uvar(3);
        w.fixed(&[0; 5]);
        assert_eq!(Reader::new(&w.buf).count(1).unwrap(), 3);
        assert!(Reader::new(&w.buf).count(2).is_err());
        let mut w = Writer::new();
        w.uvar(1 << 32);
        assert!(Reader::new(&w.buf).u32().is_err());
    }
}
