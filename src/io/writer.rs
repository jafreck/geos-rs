//! Growable string writer mirroring `geos::io::Writer`.
//!
//! Ports `include/geos/io/Writer.h` and `src/io/Writer.cpp`.

use std::fmt;

/// Buffered UTF-8 string builder mirroring `geos::io::Writer`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Writer {
    buf: String,
}

impl Writer {
    /// Creates an empty [`Writer`].
    #[inline]
    pub const fn new() -> Self {
        Self { buf: String::new() }
    }

    /// Creates an empty [`Writer`] with at least `capacity` bytes pre-allocated.
    #[inline]
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            buf: String::with_capacity(capacity),
        }
    }

    /// Ensures the internal buffer has capacity for at least `capacity` total bytes,
    /// matching C++ `std::string::reserve(capacity)`.
    #[inline]
    pub fn reserve(&mut self, capacity: usize) {
        if capacity > self.buf.len() {
            self.buf.reserve(capacity - self.buf.len());
        }
    }

    /// Appends a string slice to the output buffer.
    #[inline]
    pub fn write(&mut self, txt: &str) {
        self.buf.push_str(txt);
    }

    /// Appends a single Unicode scalar value to the output buffer.
    #[inline]
    pub fn write_char(&mut self, ch: char) {
        self.buf.push(ch);
    }

    /// Returns the accumulated output as a `&str`, mirroring `Writer::toString()`.
    #[inline]
    pub fn as_str(&self) -> &str {
        &self.buf
    }

    /// Consumes the writer and returns the accumulated `String`.
    #[inline]
    pub fn into_string(self) -> String {
        self.buf
    }

    /// Returns the current byte length of the output buffer.
    #[inline]
    pub fn len(&self) -> usize {
        self.buf.len()
    }

    /// Returns `true` if nothing has been written yet.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.buf.is_empty()
    }

    /// Clears the output buffer while retaining allocated capacity.
    #[inline]
    pub fn clear(&mut self) {
        self.buf.clear();
    }
}

impl fmt::Write for Writer {
    #[inline]
    fn write_str(&mut self, s: &str) -> fmt::Result {
        self.buf.push_str(s);
        Ok(())
    }

    #[inline]
    fn write_char(&mut self, c: char) -> fmt::Result {
        self.buf.push(c);
        Ok(())
    }
}

impl fmt::Display for Writer {
    #[inline]
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.buf)
    }
}

impl AsRef<str> for Writer {
    #[inline]
    fn as_ref(&self) -> &str {
        &self.buf
    }
}

impl From<Writer> for String {
    #[inline]
    fn from(writer: Writer) -> Self {
        writer.buf
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fmt::Write as _;

    #[test]
    fn writer_appends_reserves_and_converts() {
        let mut w = Writer::new();
        assert!(w.is_empty());
        assert_eq!(w.len(), 0);

        w.reserve(64);
        w.write("POINT (");
        write!(w, "{} {}", 1, 2).unwrap();
        w.write_char(')');

        assert!(!w.is_empty());
        assert_eq!(w.as_str(), "POINT (1 2)");
        assert_eq!(w.to_string(), "POINT (1 2)");
        assert_eq!(w.as_ref(), "POINT (1 2)");

        let s: String = w.clone().into();
        assert_eq!(s, "POINT (1 2)");

        w.clear();
        assert!(w.is_empty());
        assert_eq!(w.into_string(), "");
    }
}
