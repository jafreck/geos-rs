//! WKT string tokenizer mirroring `geos::io::StringTokenizer`.
//!
//! Ports `include/geos/io/StringTokenizer.h` and `src/io/StringTokenizer.cpp`.

/// Token category produced by [`StringTokenizer`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TokenType {
    /// End of input stream (`TT_EOF`).
    Eof,
    /// End of line (`TT_EOL`, retained for GEOS C++ enum parity).
    Eol,
    /// Numeric token parsed as an `f64` (`TT_NUMBER`), including `NaN`/`Inf`/`-Inf`.
    Number,
    /// Non-numeric word token (`TT_WORD`).
    Word,
    /// Left parenthesis `'('`.
    LParen,
    /// Right parenthesis `')'`.
    RParen,
    /// Comma `','`.
    Comma,
}

impl TokenType {
    /// Returns the punctuation character for delimiter tokens, if applicable.
    #[inline]
    pub const fn as_char(self) -> Option<char> {
        match self {
            Self::LParen => Some('('),
            Self::RParen => Some(')'),
            Self::Comma => Some(','),
            _ => None,
        }
    }
}

/// Rich token value produced by [`StringTokenizer::read_token`] and [`StringTokenizer::peek_token`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Token<'a> {
    /// End of input stream.
    Eof,
    /// End of line.
    Eol,
    /// Numeric token value.
    Number(f64),
    /// Non-numeric word slice borrowing directly from the input string.
    Word(&'a str),
    /// Left parenthesis `'('`.
    LParen,
    /// Right parenthesis `')'`.
    RParen,
    /// Comma `','`.
    Comma,
}

impl<'a> Token<'a> {
    /// Returns the corresponding [`TokenType`].
    #[inline]
    pub const fn token_type(self) -> TokenType {
        match self {
            Self::Eof => TokenType::Eof,
            Self::Eol => TokenType::Eol,
            Self::Number(_) => TokenType::Number,
            Self::Word(_) => TokenType::Word,
            Self::LParen => TokenType::LParen,
            Self::RParen => TokenType::RParen,
            Self::Comma => TokenType::Comma,
        }
    }
}

/// Zero-allocation WKT lexer matching `geos::io::StringTokenizer`.
///
/// Splits input on ASCII whitespace (`' '`, `'\n'`, `'\r'`, `'\t'`) and punctuation
/// (`'('`, `')'`, `','`). Any contiguous non-delimiter token that parses completely as an
/// IEEE-754 `f64` (including `NaN`, `Inf`, `-Inf`, `Infinity`, scientific notation) is
/// classified as [`TokenType::Number`]; otherwise it is classified as [`TokenType::Word`].
#[derive(Debug, Clone)]
pub struct StringTokenizer<'a> {
    input: &'a str,
    pos: usize,
    stok: &'a str,
    ntok: f64,
}

impl<'a> StringTokenizer<'a> {
    /// Creates a new tokenizer positioned at the start of `txt`.
    #[inline]
    pub const fn new(txt: &'a str) -> Self {
        Self {
            input: txt,
            pos: 0,
            stok: "",
            ntok: 0.0,
        }
    }

    /// Consumes and returns the next token's [`TokenType`], updating [`Self::nval`] / [`Self::sval`].
    pub fn next_token(&mut self) -> TokenType {
        let (tok, next_pos) = self.scan_from(self.pos);
        self.pos = next_pos;
        match tok {
            Token::Number(n) => {
                self.ntok = n;
                self.stok = "";
                TokenType::Number
            }
            Token::Word(w) => {
                self.ntok = 0.0;
                self.stok = w;
                TokenType::Word
            }
            other => other.token_type(),
        }
    }

    /// Consumes and returns the next rich [`Token`], also updating [`Self::nval`] / [`Self::sval`].
    pub fn read_token(&mut self) -> Token<'a> {
        let (tok, next_pos) = self.scan_from(self.pos);
        self.pos = next_pos;
        match tok {
            Token::Number(n) => {
                self.ntok = n;
                self.stok = "";
            }
            Token::Word(w) => {
                self.ntok = 0.0;
                self.stok = w;
            }
            _ => {}
        }
        tok
    }

    /// Peeks the next token's [`TokenType`] without advancing the cursor or mutating state.
    #[inline]
    pub fn peek_next_token(&self) -> TokenType {
        self.scan_from(self.pos).0.token_type()
    }

    /// Peeks the next rich [`Token`] without advancing the cursor or mutating state.
    #[inline]
    pub fn peek_token(&self) -> Token<'a> {
        self.scan_from(self.pos).0
    }

    /// Returns the numeric value of the most recently read [`TokenType::Number`].
    #[inline]
    pub const fn get_nval(&self) -> f64 {
        self.ntok
    }

    /// Alias for [`Self::get_nval`].
    #[inline]
    pub const fn nval(&self) -> f64 {
        self.ntok
    }

    /// Returns the string slice of the most recently read [`TokenType::Word`].
    #[inline]
    pub const fn get_sval(&self) -> &'a str {
        self.stok
    }

    /// Alias for [`Self::get_sval`].
    #[inline]
    pub const fn sval(&self) -> &'a str {
        self.stok
    }

    /// Returns the remaining unconsumed input slice.
    #[inline]
    pub fn remaining(&self) -> &'a str {
        &self.input[self.pos..]
    }

    #[inline]
    fn is_ws(b: u8) -> bool {
        matches!(b, b' ' | b'\n' | b'\r' | b'\t')
    }

    #[inline]
    fn is_delim(b: u8) -> bool {
        matches!(b, b' ' | b'\n' | b'\r' | b'\t' | b'(' | b')' | b',')
    }

    fn scan_from(&self, start_pos: usize) -> (Token<'a>, usize) {
        let bytes = self.input.as_bytes();
        let len = bytes.len();
        let mut i = start_pos;

        while i < len && Self::is_ws(bytes[i]) {
            i += 1;
        }
        if i >= len {
            return (Token::Eof, len);
        }

        match bytes[i] {
            b'(' => return (Token::LParen, i + 1),
            b')' => return (Token::RParen, i + 1),
            b',' => return (Token::Comma, i + 1),
            _ => {}
        }

        let start = i;
        while i < len && !Self::is_delim(bytes[i]) {
            i += 1;
        }
        let slice = &self.input[start..i];
        match slice.parse::<f64>() {
            Ok(v) => (Token::Number(v), i),
            Err(_) => (Token::Word(slice), i),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tokenize_basic_wkt_point() {
        let mut tok = StringTokenizer::new("  POINT Z ( 10.5 -20.25, 3e2 )  ");
        assert_eq!(tok.peek_next_token(), TokenType::Word);
        assert_eq!(tok.next_token(), TokenType::Word);
        assert_eq!(tok.get_sval(), "POINT");
        assert_eq!(tok.get_nval(), 0.0);

        assert_eq!(tok.next_token(), TokenType::Word);
        assert_eq!(tok.get_sval(), "Z");

        assert_eq!(tok.peek_next_token(), TokenType::LParen);
        assert_eq!(tok.next_token(), TokenType::LParen);
        assert_eq!(TokenType::LParen.as_char(), Some('('));

        assert_eq!(tok.peek_next_token(), TokenType::Number);
        assert_eq!(tok.next_token(), TokenType::Number);
        assert_eq!(tok.get_nval(), 10.5);
        assert_eq!(tok.get_sval(), "");

        assert_eq!(tok.next_token(), TokenType::Number);
        assert_eq!(tok.get_nval(), -20.25);

        assert_eq!(tok.next_token(), TokenType::Comma);
        assert_eq!(tok.next_token(), TokenType::Number);
        assert_eq!(tok.get_nval(), 300.0);

        assert_eq!(tok.next_token(), TokenType::RParen);
        assert_eq!(tok.peek_next_token(), TokenType::Eof);
        assert_eq!(tok.next_token(), TokenType::Eof);
        // Repeated EOF calls stay at EOF
        assert_eq!(tok.next_token(), TokenType::Eof);
    }

    #[test]
    fn tokenize_special_floats_and_edge_cases() {
        let mut tok = StringTokenizer::new("NaN -nan inf +INF -Infinity .5 5. +1.25e-1 123abc .");

        assert_eq!(tok.next_token(), TokenType::Number);
        assert!(tok.nval().is_nan());

        assert_eq!(tok.next_token(), TokenType::Number);
        assert!(tok.nval().is_nan());

        assert_eq!(tok.next_token(), TokenType::Number);
        assert!(tok.nval().is_infinite() && tok.nval().is_sign_positive());

        assert_eq!(tok.next_token(), TokenType::Number);
        assert!(tok.nval().is_infinite() && tok.nval().is_sign_positive());

        assert_eq!(tok.next_token(), TokenType::Number);
        assert!(tok.nval().is_infinite() && tok.nval().is_sign_negative());

        assert_eq!(tok.read_token(), Token::Number(0.5));
        assert_eq!(tok.read_token(), Token::Number(5.0));
        assert_eq!(tok.read_token(), Token::Number(0.125));
        assert_eq!(tok.read_token(), Token::Word("123abc"));
        assert_eq!(tok.read_token(), Token::Word("."));
        assert_eq!(tok.read_token(), Token::Eof);
    }

    #[test]
    fn tokenize_empty_whitespace_and_utf8() {
        let mut empty = StringTokenizer::new(" \t\r\n ");
        assert_eq!(empty.peek_token(), Token::Eof);
        assert_eq!(empty.read_token(), Token::Eof);

        // Non-ASCII UTF-8 word does not panic on byte scanning
        let mut utf8 = StringTokenizer::new("PÖINT(1 2)");
        assert_eq!(utf8.read_token(), Token::Word("PÖINT"));
        assert_eq!(utf8.read_token(), Token::LParen);
        assert_eq!(utf8.read_token(), Token::Number(1.0));
        assert_eq!(utf8.read_token(), Token::Number(2.0));
        assert_eq!(utf8.read_token(), Token::RParen);
        assert_eq!(utf8.read_token(), Token::Eof);
    }

    #[test]
    fn peek_does_not_clobber_last_token_values() {
        let mut tok = StringTokenizer::new("POINT 42");
        assert_eq!(tok.next_token(), TokenType::Word);
        assert_eq!(tok.sval(), "POINT");
        assert_eq!(tok.peek_token(), Token::Number(42.0));
        // sval/nval remain from last consumed token
        assert_eq!(tok.sval(), "POINT");
        assert_eq!(tok.nval(), 0.0);
        assert_eq!(tok.next_token(), TokenType::Number);
        assert_eq!(tok.nval(), 42.0);
    }
}
