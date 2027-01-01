//! Verilog-A lexical scanner supporting IEEE 1364-2005 tokens, SPICE scale suffixes
//! (`T/G/M/k/K/m/u/n/p/f/a`), attribute delimiters `(* ... *)`, system functions (`$temperature`,
//! `$vt`, `$mfactor`, `$limit`, `$param_given`, `$abstime`, ...), and contribution/logical ops.

use crate::error::{Diagnostic, DiagnosticKind, Result};
use crate::span::{SourceMap, Span};

/// Lexical token kind for Verilog-A source code.
#[derive(Clone, Debug, PartialEq)]
pub enum TokenKind {
    // Core Verilog-A keywords
    /// `module`
    Module,
    /// `endmodule`
    Endmodule,
    /// `discipline`
    Discipline,
    /// `enddiscipline`
    Enddiscipline,
    /// `nature`
    Nature,
    /// `endnature`
    Endnature,
    /// `analog`
    Analog,
    /// `function`
    Function,
    /// `endfunction`
    Endfunction,
    /// `begin`
    Begin,
    /// `end`
    End,
    /// `input`
    Input,
    /// `output`
    Output,
    /// `inout`
    Inout,
    /// `parameter`
    Parameter,
    /// `localparam`
    Localparam,
    /// `real`
    Real,
    /// `integer`
    Integer,
    /// `string`
    StringKw,
    /// `branch`
    Branch,
    /// `ground`
    Ground,
    /// `from`
    From,
    /// `exclude`
    Exclude,
    /// `if`
    If,
    /// `else`
    Else,
    /// `while`
    While,
    /// `for`
    For,
    /// `case`
    Case,
    /// `default`
    Default,
    /// `endcase`
    Endcase,
    /// `aliasparam`
    Aliasparam,
    /// `inf`
    Inf,

    // Identifiers & literals
    /// User identifier (e.g. `electrical`, `V`, `I`, `vds`, `VFB`).
    Ident(String),
    /// System function or task identifier without leading `$` (e.g. `"temperature"`, `"vt"`).
    SysIdent(String),
    /// Floating-point literal (already multiplied by any SPICE scale suffix).
    RealLit(f64),
    /// Integer literal.
    IntLit(i64),
    /// Unescaped string literal.
    StringLit(String),

    // Multi-character operators & delimiters
    /// `<+` (branch contribution operator)
    Contribute,
    /// `(*` (attribute open)
    AttrStart,
    /// `*)` (attribute close)
    AttrEnd,
    /// `**` (exponentiation)
    StarStar,
    /// `==`
    EqEq,
    /// `!=`
    BangEq,
    /// `<=`
    Le,
    /// `>=`
    Ge,
    /// `&&`
    AmpAmp,
    /// `||`
    PipePipe,
    /// `<<`
    Shl,
    /// `>>`
    Shr,
    /// `+=`
    PlusEq,
    /// `-=`
    MinusEq,
    /// `*=`
    StarEq,
    /// `/=`
    SlashEq,

    // Single-character operators & punctuation
    /// `+`
    Plus,
    /// `-`
    Minus,
    /// `*`
    Star,
    /// `/`
    Slash,
    /// `%`
    Percent,
    /// `<`
    Lt,
    /// `>`
    Gt,
    /// `!`
    Bang,
    /// `&`
    Amp,
    /// `|`
    Pipe,
    /// `^`
    Caret,
    /// `~`
    Tilde,
    /// `=`
    Eq,
    /// `?`
    Question,
    /// `:`
    Colon,
    /// `;`
    Semi,
    /// `,`
    Comma,
    /// `.`
    Dot,
    /// `(`
    LParen,
    /// `)`
    RParen,
    /// `[`
    LBracket,
    /// `]`
    RBracket,
    /// `{`
    LBrace,
    /// `}`
    RBrace,

    /// End of token stream.
    Eof,
}

/// A scanned token paired with its exact source byte [`Span`].
#[derive(Clone, Debug, PartialEq)]
pub struct Token {
    /// Discriminated token payload.
    pub kind: TokenKind,
    /// Byte span in the lexed source buffer.
    pub span: Span,
}

/// Tokenize Verilog-A `source` (using default `<input>` file label for diagnostics).
pub fn lex(source: &str) -> Result<Vec<Token>> {
    let map = SourceMap::new("<input>", source);
    lex_with_map(source, &map)
}

/// Tokenize Verilog-A `source`, attaching file/line/column coordinates from `map` on error.
pub fn lex_with_map(source: &str, map: &SourceMap) -> Result<Vec<Token>> {
    let bytes = source.as_bytes();
    let len = bytes.len();
    let mut tokens = Vec::new();
    let mut i = 0;

    while i < len {
        let b = bytes[i];
        // Skip whitespace.
        if b.is_ascii_whitespace() {
            i += 1;
            continue;
        }
        // Skip comments even if caller bypassed the preprocessor.
        if b == b'/' && i + 1 < len && bytes[i + 1] == b'/' {
            i += 2;
            while i < len && bytes[i] != b'\n' {
                i += 1;
            }
            continue;
        }
        if b == b'/' && i + 1 < len && bytes[i + 1] == b'*' {
            let start = i;
            i += 2;
            let mut closed = false;
            while i + 1 < len {
                if bytes[i] == b'*' && bytes[i + 1] == b'/' {
                    i += 2;
                    closed = true;
                    break;
                }
                i += 1;
            }
            if !closed {
                return Err(Diagnostic::new(
                    DiagnosticKind::Lexer,
                    Span::new(start, len),
                    "unterminated block comment `/*`",
                )
                .with_source_map(map, source));
            }
            continue;
        }

        let start = i;

        // String literal
        if b == b'"' {
            i += 1;
            let mut val = String::new();
            let mut closed = false;
            while i < len {
                let c = bytes[i];
                if c == b'"' {
                    i += 1;
                    closed = true;
                    break;
                }
                if c == b'\n' {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Lexer,
                        Span::new(start, i),
                        "unterminated string literal before newline",
                    )
                    .with_source_map(map, source));
                }
                if c == b'\\' && i + 1 < len {
                    i += 1;
                    match bytes[i] {
                        b'"' => {
                            val.push('"');
                            i += 1;
                        }
                        b'\\' => {
                            val.push('\\');
                            i += 1;
                        }
                        b'n' => {
                            val.push('\n');
                            i += 1;
                        }
                        b't' => {
                            val.push('\t');
                            i += 1;
                        }
                        b'r' => {
                            val.push('\r');
                            i += 1;
                        }
                        _ => {
                            let ch = source[i..].chars().next().expect("valid UTF-8");
                            val.push(ch);
                            i += ch.len_utf8();
                        }
                    }
                } else {
                    let ch = source[i..].chars().next().expect("valid UTF-8");
                    val.push(ch);
                    i += ch.len_utf8();
                }
            }
            if !closed {
                return Err(Diagnostic::new(
                    DiagnosticKind::Lexer,
                    Span::new(start, len),
                    "unterminated string literal at end of input",
                )
                .with_source_map(map, source));
            }
            tokens.push(Token {
                kind: TokenKind::StringLit(val),
                span: Span::new(start, i),
            });
            continue;
        }

        // System identifier (`$temperature`, `$vt`, `$mfactor`, `$limit`, `$param_given`, `$abstime`, ...)
        if b == b'$' {
            i += 1;
            let name_start = i;
            if i < len && (bytes[i].is_ascii_alphabetic() || bytes[i] == b'_') {
                i += 1;
                while i < len && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_') {
                    i += 1;
                }
                tokens.push(Token {
                    kind: TokenKind::SysIdent(source[name_start..i].to_owned()),
                    span: Span::new(start, i),
                });
                continue;
            }
            return Err(Diagnostic::new(
                DiagnosticKind::Lexer,
                Span::new(start, i),
                "expected system function identifier after `$`",
            )
            .with_source_map(map, source));
        }

        // Numeric literal (integer, float, or float with SPICE scale suffix)
        if b.is_ascii_digit() || (b == b'.' && i + 1 < len && bytes[i + 1].is_ascii_digit()) {
            let (kind, end) = scan_number(source, start, map)?;
            i = end;
            tokens.push(Token {
                kind,
                span: Span::new(start, i),
            });
            continue;
        }

        // Identifier or keyword
        if b.is_ascii_alphabetic() || b == b'_' {
            i += 1;
            while i < len
                && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_' || bytes[i] == b'$')
            {
                i += 1;
            }
            let ident = &source[start..i];
            let kind = match ident {
                "module" => TokenKind::Module,
                "endmodule" => TokenKind::Endmodule,
                "discipline" => TokenKind::Discipline,
                "enddiscipline" => TokenKind::Enddiscipline,
                "nature" => TokenKind::Nature,
                "endnature" => TokenKind::Endnature,
                "analog" => TokenKind::Analog,
                "function" => TokenKind::Function,
                "endfunction" => TokenKind::Endfunction,
                "begin" => TokenKind::Begin,
                "end" => TokenKind::End,
                "input" => TokenKind::Input,
                "output" => TokenKind::Output,
                "inout" => TokenKind::Inout,
                "parameter" => TokenKind::Parameter,
                "localparam" => TokenKind::Localparam,
                "real" => TokenKind::Real,
                "integer" => TokenKind::Integer,
                "string" => TokenKind::StringKw,
                "branch" => TokenKind::Branch,
                "ground" => TokenKind::Ground,
                "from" => TokenKind::From,
                "exclude" => TokenKind::Exclude,
                "if" => TokenKind::If,
                "else" => TokenKind::Else,
                "while" => TokenKind::While,
                "for" => TokenKind::For,
                "case" => TokenKind::Case,
                "default" => TokenKind::Default,
                "endcase" => TokenKind::Endcase,
                "aliasparam" => TokenKind::Aliasparam,
                "inf" => TokenKind::Inf,
                _ => TokenKind::Ident(ident.to_owned()),
            };
            tokens.push(Token {
                kind,
                span: Span::new(start, i),
            });
            continue;
        }

        // Two-character operators and delimiters
        let next = bytes.get(i + 1).copied();
        let two = match (b, next) {
            (b'<', Some(b'+')) => Some(TokenKind::Contribute),
            (b'(', Some(b'*')) => Some(TokenKind::AttrStart),
            (b'*', Some(b')')) => Some(TokenKind::AttrEnd),
            (b'*', Some(b'*')) => Some(TokenKind::StarStar),
            (b'=', Some(b'=')) => Some(TokenKind::EqEq),
            (b'!', Some(b'=')) => Some(TokenKind::BangEq),
            (b'<', Some(b'=')) => Some(TokenKind::Le),
            (b'>', Some(b'=')) => Some(TokenKind::Ge),
            (b'&', Some(b'&')) => Some(TokenKind::AmpAmp),
            (b'|', Some(b'|')) => Some(TokenKind::PipePipe),
            (b'<', Some(b'<')) => Some(TokenKind::Shl),
            (b'>', Some(b'>')) => Some(TokenKind::Shr),
            (b'+', Some(b'=')) => Some(TokenKind::PlusEq),
            (b'-', Some(b'=')) => Some(TokenKind::MinusEq),
            (b'*', Some(b'=')) => Some(TokenKind::StarEq),
            (b'/', Some(b'=')) => Some(TokenKind::SlashEq),
            _ => None,
        };
        if let Some(kind) = two {
            i += 2;
            tokens.push(Token {
                kind,
                span: Span::new(start, i),
            });
            continue;
        }

        // Single-character operators and delimiters
        let one = match b {
            b'+' => TokenKind::Plus,
            b'-' => TokenKind::Minus,
            b'*' => TokenKind::Star,
            b'/' => TokenKind::Slash,
            b'%' => TokenKind::Percent,
            b'<' => TokenKind::Lt,
            b'>' => TokenKind::Gt,
            b'!' => TokenKind::Bang,
            b'&' => TokenKind::Amp,
            b'|' => TokenKind::Pipe,
            b'^' => TokenKind::Caret,
            b'~' => TokenKind::Tilde,
            b'=' => TokenKind::Eq,
            b'?' => TokenKind::Question,
            b':' => TokenKind::Colon,
            b';' => TokenKind::Semi,
            b',' => TokenKind::Comma,
            b'.' => TokenKind::Dot,
            b'(' => TokenKind::LParen,
            b')' => TokenKind::RParen,
            b'[' => TokenKind::LBracket,
            b']' => TokenKind::RBracket,
            b'{' => TokenKind::LBrace,
            b'}' => TokenKind::RBrace,
            _ => {
                let ch = source[i..].chars().next().expect("valid UTF-8");
                return Err(Diagnostic::new(
                    DiagnosticKind::Lexer,
                    Span::new(start, i + ch.len_utf8()),
                    format!("unexpected character `{ch}`"),
                )
                .with_source_map(map, source));
            }
        };
        i += 1;
        tokens.push(Token {
            kind: one,
            span: Span::new(start, i),
        });
    }

    tokens.push(Token {
        kind: TokenKind::Eof,
        span: Span::point(len),
    });
    Ok(tokens)
}

fn scan_number(source: &str, start: usize, map: &SourceMap) -> Result<(TokenKind, usize)> {
    let bytes = source.as_bytes();
    let len = bytes.len();
    let mut i = start;

    // Optional hexadecimal integer literal `0x...` / `0X...`.
    if bytes[i] == b'0' && i + 1 < len && (bytes[i + 1] == b'x' || bytes[i + 1] == b'X') {
        i += 2;
        let hex_start = i;
        while i < len && (bytes[i].is_ascii_hexdigit() || bytes[i] == b'_') {
            i += 1;
        }
        let cleaned: String = source[hex_start..i].chars().filter(|&c| c != '_').collect();
        if cleaned.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Lexer,
                Span::new(start, i),
                "expected hexadecimal digits after `0x`",
            )
            .with_source_map(map, source));
        }
        let val = i64::from_str_radix(&cleaned, 16).map_err(|_| {
            Diagnostic::new(
                DiagnosticKind::Lexer,
                Span::new(start, i),
                format!("invalid hexadecimal literal `{}`", &source[start..i]),
            )
            .with_source_map(map, source)
        })?;
        return Ok((TokenKind::IntLit(val), i));
    }

    let mut is_real = false;
    while i < len && (bytes[i].is_ascii_digit() || bytes[i] == b'_') {
        i += 1;
    }
    if i < len && bytes[i] == b'.' {
        is_real = true;
        i += 1;
        while i < len && (bytes[i].is_ascii_digit() || bytes[i] == b'_') {
            i += 1;
        }
    }

    // Scientific exponent `e`/`E` vs single-letter Verilog-A / SPICE scale factor.
    if i < len && (bytes[i] == b'e' || bytes[i] == b'E') {
        is_real = true;
        i += 1;
        if i < len && (bytes[i] == b'+' || bytes[i] == b'-') {
            i += 1;
        }
        let exp_start = i;
        while i < len && (bytes[i].is_ascii_digit() || bytes[i] == b'_') {
            i += 1;
        }
        if i == exp_start {
            return Err(Diagnostic::new(
                DiagnosticKind::Lexer,
                Span::new(start, i),
                format!("expected exponent digits in `{}`", &source[start..i]),
            )
            .with_source_map(map, source));
        }
    } else if i < len && bytes[i].is_ascii_alphabetic() {
        let suffix_start = i;
        while i < len && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_') {
            i += 1;
        }
        let suffix = &source[suffix_start..i];
        let scale_factor = match suffix {
            "T" => 1.0e12,
            "G" => 1.0e9,
            "M" => 1.0e6,
            "K" | "k" => 1.0e3,
            "m" => 1.0e-3,
            "u" => 1.0e-6,
            "n" => 1.0e-9,
            "p" => 1.0e-12,
            "f" => 1.0e-15,
            "a" => 1.0e-18,
            _ => {
                return Err(Diagnostic::new(
                    DiagnosticKind::Lexer,
                    Span::new(start, i),
                    format!("unknown numeric scale suffix `{suffix}`"),
                )
                .with_source_map(map, source));
            }
        };
        let mantissa: String = source[start..suffix_start]
            .chars()
            .filter(|&c| c != '_')
            .collect();
        let val = mantissa.parse::<f64>().map_err(|_| {
            Diagnostic::new(
                DiagnosticKind::Lexer,
                Span::new(start, i),
                format!("invalid real literal `{}`", &source[start..i]),
            )
            .with_source_map(map, source)
        })?;
        return Ok((TokenKind::RealLit(val * scale_factor), i));
    }

    // Reject stray trailing identifier characters after an exponent (e.g. `1e3foo`).
    if i < len && (bytes[i].is_ascii_alphabetic() || bytes[i] == b'_') {
        let bad_end = {
            let mut k = i;
            while k < len && (bytes[k].is_ascii_alphanumeric() || bytes[k] == b'_') {
                k += 1;
            }
            k
        };
        return Err(Diagnostic::new(
            DiagnosticKind::Lexer,
            Span::new(start, bad_end),
            format!(
                "unexpected suffix in numeric literal `{}`",
                &source[start..bad_end]
            ),
        )
        .with_source_map(map, source));
    }

    let cleaned: String = source[start..i].chars().filter(|&c| c != '_').collect();
    if is_real {
        let val = cleaned.parse::<f64>().map_err(|_| {
            Diagnostic::new(
                DiagnosticKind::Lexer,
                Span::new(start, i),
                format!("invalid real literal `{}`", &source[start..i]),
            )
            .with_source_map(map, source)
        })?;
        Ok((TokenKind::RealLit(val), i))
    } else {
        let val = cleaned.parse::<i64>().map_err(|_| {
            Diagnostic::new(
                DiagnosticKind::Lexer,
                Span::new(start, i),
                format!("invalid integer literal `{}`", &source[start..i]),
            )
            .with_source_map(map, source)
        })?;
        Ok((TokenKind::IntLit(val), i))
    }
}
