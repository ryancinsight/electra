//! Source byte spans, 1-based line/column positions, and source-map lookup.

use std::fmt;

/// Half-open byte offset range `[start, end)` within a source buffer.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Span {
    /// Inclusive starting byte offset.
    pub start: usize,
    /// Exclusive ending byte offset.
    pub end: usize,
}

impl Span {
    /// Create a byte span `[start, end)`.
    #[inline]
    #[must_use]
    pub const fn new(start: usize, end: usize) -> Self {
        Self { start, end }
    }

    /// Create a zero-length point span at byte offset `pos`.
    #[inline]
    #[must_use]
    pub const fn point(pos: usize) -> Self {
        Self {
            start: pos,
            end: pos,
        }
    }

    /// Return the smallest span enclosing both `self` and `other`.
    #[inline]
    #[must_use]
    pub const fn merge(self, other: Self) -> Self {
        let start = if self.start < other.start {
            self.start
        } else {
            other.start
        };
        let end = if self.end > other.end {
            self.end
        } else {
            other.end
        };
        Self { start, end }
    }

    /// Length of the span in bytes.
    #[inline]
    #[must_use]
    pub const fn len(self) -> usize {
        self.end.saturating_sub(self.start)
    }

    /// True if the span has zero length.
    #[inline]
    #[must_use]
    pub const fn is_empty(self) -> bool {
        self.start >= self.end
    }

    /// Slice `source` safely using this span, returning an empty slice if out of bounds or not on
    /// UTF-8 character boundaries.
    #[must_use]
    pub fn slice(self, source: &str) -> &str {
        source.get(self.start..self.end).unwrap_or("")
    }
}

/// 1-based line and column coordinate within a source file.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct LineCol {
    /// 1-based line number.
    pub line: usize,
    /// 1-based column number (in Unicode scalar values).
    pub col: usize,
}

impl fmt::Display for LineCol {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}:{}", self.line, self.col)
    }
}

/// Resolved file name and 1-based start/end coordinates for a [`Span`].
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct SourceLocation {
    /// Logical file or buffer name.
    pub file: String,
    /// Starting 1-based line and column.
    pub start: LineCol,
    /// Ending 1-based line and column.
    pub end: LineCol,
}

impl fmt::Display for SourceLocation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}:{}", self.file, self.start)
    }
}

/// Precomputed line-start table for fast `O(log N)` byte-offset to [`LineCol`] lookup.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SourceMap {
    file: String,
    source_len: usize,
    line_starts: Vec<usize>,
}

impl SourceMap {
    /// Build a [`SourceMap`] for `source` labeled with `file`.
    #[must_use]
    pub fn new(file: impl Into<String>, source: &str) -> Self {
        let mut line_starts = vec![0];
        for (idx, byte) in source.bytes().enumerate() {
            if byte == b'\n' {
                line_starts.push(idx + 1);
            }
        }
        Self {
            file: file.into(),
            source_len: source.len(),
            line_starts,
        }
    }

    /// Logical file or buffer name.
    #[must_use]
    pub fn file(&self) -> &str {
        &self.file
    }

    /// Total number of lines in the source buffer.
    #[must_use]
    pub fn line_count(&self) -> usize {
        self.line_starts.len()
    }

    /// Convert a byte offset into a 1-based [`LineCol`] coordinate.
    #[must_use]
    pub fn line_col(&self, offset: usize, source: &str) -> LineCol {
        let clamped = offset.min(self.source_len).min(source.len());
        let line_idx = match self.line_starts.binary_search(&clamped) {
            Ok(i) => i,
            Err(i) => i.saturating_sub(1),
        };
        let line_start = self.line_starts[line_idx];
        let mut col_end = clamped;
        while col_end > line_start && !source.is_char_boundary(col_end) {
            col_end -= 1;
        }
        let col = source
            .get(line_start..col_end)
            .map_or(0, |s| s.chars().count())
            + 1;
        LineCol {
            line: line_idx + 1,
            col,
        }
    }

    /// Resolve a [`Span`] into a [`SourceLocation`].
    #[must_use]
    pub fn location(&self, span: Span, source: &str) -> SourceLocation {
        SourceLocation {
            file: self.file.clone(),
            start: self.line_col(span.start, source),
            end: self.line_col(span.end, source),
        }
    }

    /// Return the raw text (without trailing `\r`/`\n`) of 1-based line `line_no`.
    #[must_use]
    pub fn line_text<'a>(&self, line_no: usize, source: &'a str) -> Option<&'a str> {
        let idx = line_no.checked_sub(1)?;
        let start = *self.line_starts.get(idx)?;
        let end = self
            .line_starts
            .get(idx + 1)
            .copied()
            .unwrap_or(source.len());
        let raw = source.get(start..end)?;
        Some(raw.trim_end_matches(['\r', '\n']))
    }
}
