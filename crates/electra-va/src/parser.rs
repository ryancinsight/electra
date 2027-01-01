//! Recursive-descent and Pratt expression parser for IEEE 1364-2005 Verilog-A compact models.

use crate::ast::{
    AliasParamDecl, AnalogFnParam, AnalogFunctionDecl, AssignOp, Attribute, BinaryOp, BoundKind,
    BranchAccess, BranchDecl, DisciplineDecl, Expr, ExprKind, ModuleDecl, NatureDecl, NetDecl,
    ParamDecl, ParamType, PortDecl, PortDirection, RangeBound, RangeEndpoint, SourceFile, Stmt,
    TopItem, UnaryOp, VarDecl, VarInit, VarType,
};
use crate::error::{Diagnostic, DiagnosticKind, Result};
use crate::lexer::{Token, TokenKind, lex_with_map};
use crate::preproc::{IncludeResolver, NoIncludes, PreprocOptions, preprocess};
use crate::span::{SourceMap, Span};

/// Preprocess (with [`NoIncludes`]), lex, and parse a Verilog-A source string into a [`SourceFile`].
pub fn parse_str(source: &str) -> Result<SourceFile> {
    parse_with_includes(source, &NoIncludes, &PreprocOptions::default())
}

/// Preprocess with `resolver` and `options`, lex, and parse Verilog-A source into a [`SourceFile`].
pub fn parse_with_includes(
    source: &str,
    resolver: &dyn IncludeResolver,
    options: &PreprocOptions,
) -> Result<SourceFile> {
    let preprocessed = preprocess(source, resolver, options)?;
    parse_preprocessed(&preprocessed, &options.file_name)
}

/// Lex and parse already-preprocessed Verilog-A source into a [`SourceFile`].
pub fn parse_preprocessed(source: &str, file_name: &str) -> Result<SourceFile> {
    let map = SourceMap::new(file_name, source);
    let tokens = lex_with_map(source, &map)?;
    parse_tokens(&tokens, &map, source)
}

/// Parse a pre-lexed [`Token`] slice into a [`SourceFile`].
pub fn parse_tokens(tokens: &[Token], map: &SourceMap, source: &str) -> Result<SourceFile> {
    let mut parser = Parser {
        tokens,
        pos: 0,
        map,
        source,
    };
    parser.parse_source_file()
}

struct Parser<'a> {
    tokens: &'a [Token],
    pos: usize,
    map: &'a SourceMap,
    source: &'a str,
}

impl<'a> Parser<'a> {
    #[inline]
    fn peek(&self) -> &'a Token {
        self.tokens
            .get(self.pos)
            .unwrap_or_else(|| self.tokens.last().expect("token stream has Eof"))
    }

    #[inline]
    fn peek_n(&self, offset: usize) -> &'a Token {
        self.tokens
            .get(self.pos + offset)
            .unwrap_or_else(|| self.tokens.last().expect("token stream has Eof"))
    }

    #[inline]
    fn advance(&mut self) -> &'a Token {
        let tok = self.peek();
        if self.pos + 1 < self.tokens.len() {
            self.pos += 1;
        }
        tok
    }

    #[inline]
    fn check(&self, kind: &TokenKind) -> bool {
        &self.peek().kind == kind
    }

    fn eat(&mut self, kind: &TokenKind) -> Option<&'a Token> {
        if self.check(kind) {
            Some(self.advance())
        } else {
            None
        }
    }

    fn err(&self, span: Span, msg: impl Into<String>) -> Diagnostic {
        Diagnostic::new(DiagnosticKind::Parser, span, msg).with_source_map(self.map, self.source)
    }

    fn expect(&mut self, kind: &TokenKind, expected_desc: &str) -> Result<&'a Token> {
        if self.check(kind) {
            Ok(self.advance())
        } else {
            let tok = self.peek();
            Err(self.err(
                tok.span,
                format!("expected {expected_desc}, found {:?}", tok.kind),
            ))
        }
    }

    fn expect_ident(&mut self, what: &str) -> Result<(String, Span)> {
        let tok = self.peek();
        if let TokenKind::Ident(name) = &tok.kind {
            let span = tok.span;
            let s = name.clone();
            self.advance();
            Ok((s, span))
        } else {
            Err(self.err(
                tok.span,
                format!("expected {what} identifier, found {:?}", tok.kind),
            ))
        }
    }

    fn parse_source_file(&mut self) -> Result<SourceFile> {
        let mut items = Vec::new();
        while !self.check(&TokenKind::Eof) {
            let attrs = self.parse_attributes()?;
            match &self.peek().kind {
                TokenKind::Nature => {
                    if !attrs.is_empty() {
                        return Err(
                            self.err(attrs[0].span, "attributes are not valid before `nature`")
                        );
                    }
                    items.push(TopItem::Nature(self.parse_nature()?));
                }
                TokenKind::Discipline => {
                    if !attrs.is_empty() {
                        return Err(self.err(
                            attrs[0].span,
                            "attributes are not valid before `discipline`",
                        ));
                    }
                    items.push(TopItem::Discipline(self.parse_discipline()?));
                }
                TokenKind::Module => {
                    items.push(TopItem::Module(self.parse_module(attrs)?));
                }
                TokenKind::Semi => {
                    self.advance();
                }
                other => {
                    let span = self.peek().span;
                    return Err(self.err(
                        span,
                        format!("expected `nature`, `discipline`, or `module`, found {other:?}"),
                    ));
                }
            }
        }
        Ok(SourceFile { items })
    }

    fn parse_attributes(&mut self) -> Result<Vec<Attribute>> {
        let mut attrs = Vec::new();
        while self.eat(&TokenKind::AttrStart).is_some() {
            if self.eat(&TokenKind::AttrEnd).is_some() {
                continue;
            }
            loop {
                let (name, name_span) = self.expect_ident("attribute")?;
                let (value, end_span) = if self.eat(&TokenKind::Eq).is_some() {
                    let expr = self.parse_expr()?;
                    let end = expr.span;
                    (Some(expr), end)
                } else {
                    (None, name_span)
                };
                attrs.push(Attribute {
                    name,
                    value,
                    span: name_span.merge(end_span),
                });
                if self.eat(&TokenKind::Comma).is_none() {
                    break;
                }
            }
            self.expect(&TokenKind::AttrEnd, "`*)`")?;
        }
        Ok(attrs)
    }

    fn parse_nature(&mut self) -> Result<NatureDecl> {
        let start = self.expect(&TokenKind::Nature, "`nature`")?.span;
        let (name, _) = self.expect_ident("nature name")?;
        let parent = if self.eat(&TokenKind::Colon).is_some() {
            Some(self.expect_ident("parent nature")?.0)
        } else {
            None
        };
        self.expect(&TokenKind::Semi, "`;`")?;
        let mut attributes = Vec::new();
        while !self.check(&TokenKind::Endnature) && !self.check(&TokenKind::Eof) {
            let (attr_name, _) = self.expect_ident("nature attribute")?;
            self.expect(&TokenKind::Eq, "`=`")?;
            let val = self.parse_expr()?;
            self.expect(&TokenKind::Semi, "`;`")?;
            attributes.push((attr_name, val));
        }
        let end = self.expect(&TokenKind::Endnature, "`endnature`")?.span;
        Ok(NatureDecl {
            name,
            parent,
            attributes,
            span: start.merge(end),
        })
    }

    fn parse_discipline(&mut self) -> Result<DisciplineDecl> {
        let start = self.expect(&TokenKind::Discipline, "`discipline`")?.span;
        let (name, _) = self.expect_ident("discipline name")?;
        self.expect(&TokenKind::Semi, "`;`")?;
        let mut domain = None;
        let mut potential = None;
        let mut flow = None;
        while !self.check(&TokenKind::Enddiscipline) && !self.check(&TokenKind::Eof) {
            let (field, fspan) = self.expect_ident("discipline item")?;
            let (val, _) = self.expect_ident("discipline value")?;
            self.expect(&TokenKind::Semi, "`;`")?;
            match field.as_str() {
                "domain" => domain = Some(val),
                "potential" => potential = Some(val),
                "flow" => flow = Some(val),
                other => {
                    return Err(
                        self.err(fspan, format!("unsupported discipline property `{other}`"))
                    );
                }
            }
        }
        let end = self
            .expect(&TokenKind::Enddiscipline, "`enddiscipline`")?
            .span;
        Ok(DisciplineDecl {
            name,
            domain,
            potential,
            flow,
            span: start.merge(end),
        })
    }

    fn parse_module(&mut self, attributes: Vec<Attribute>) -> Result<ModuleDecl> {
        let start = self.expect(&TokenKind::Module, "`module`")?.span;
        let (name, _) = self.expect_ident("module name")?;
        let mut ports = Vec::new();
        let mut port_decls = Vec::new();
        let mut nets = Vec::new();
        let mut branches = Vec::new();
        let mut params = Vec::new();
        let mut aliases = Vec::new();
        let mut vars = Vec::new();
        let mut functions = Vec::new();
        let mut analog_blocks = Vec::new();

        // Port list `(...)` (optional for zero-port testbench modules).
        if self.eat(&TokenKind::LParen).is_some() {
            if !self.check(&TokenKind::RParen) {
                loop {
                    let maybe_dir = match self.peek().kind {
                        TokenKind::Input => Some(PortDirection::Input),
                        TokenKind::Output => Some(PortDirection::Output),
                        TokenKind::Inout => Some(PortDirection::Inout),
                        _ => None,
                    };
                    if let Some(direction) = maybe_dir {
                        let dspan = self.advance().span;
                        // ANSI port style: `inout electrical d` or `inout d`.
                        let (first, fspan) = self.expect_ident("port or discipline")?;
                        if let TokenKind::Ident(_) = &self.peek().kind {
                            let (pname, pspan) = self.expect_ident("port name")?;
                            ports.push(pname.clone());
                            port_decls.push(PortDecl {
                                direction,
                                discipline: Some(first.clone()),
                                names: vec![pname.clone()],
                                span: dspan.merge(pspan),
                            });
                            nets.push(NetDecl {
                                discipline: first,
                                is_ground: false,
                                names: vec![pname],
                                span: dspan.merge(pspan),
                            });
                        } else {
                            ports.push(first.clone());
                            port_decls.push(PortDecl {
                                direction,
                                discipline: None,
                                names: vec![first],
                                span: dspan.merge(fspan),
                            });
                        }
                    } else {
                        let (pname, _) = self.expect_ident("port name")?;
                        ports.push(pname);
                    }
                    if self.eat(&TokenKind::Comma).is_none() {
                        break;
                    }
                }
            }
            self.expect(&TokenKind::RParen, "`)`")?;
        }
        self.expect(&TokenKind::Semi, "`;`")?;

        // Module body items until `endmodule`.
        while !self.check(&TokenKind::Endmodule) && !self.check(&TokenKind::Eof) {
            let item_attrs = self.parse_attributes()?;
            match &self.peek().kind {
                TokenKind::Input | TokenKind::Output | TokenKind::Inout => {
                    port_decls.push(self.parse_port_decl()?);
                }
                TokenKind::Ground => {
                    nets.push(self.parse_ground_decl()?);
                }
                TokenKind::Branch => {
                    branches.extend(self.parse_branch_decl()?);
                }
                TokenKind::Parameter | TokenKind::Localparam => {
                    params.push(self.parse_param_decl(item_attrs)?);
                }
                TokenKind::Aliasparam => {
                    aliases.push(self.parse_aliasparam_decl()?);
                }
                TokenKind::Real | TokenKind::Integer => {
                    vars.push(self.parse_var_decl(item_attrs)?);
                }
                TokenKind::Analog => {
                    if self.peek_n(1).kind == TokenKind::Function {
                        functions.push(self.parse_analog_function()?);
                    } else {
                        self.advance(); // consume `analog`
                        analog_blocks.push(self.parse_stmt()?);
                    }
                }
                TokenKind::Ident(_) => {
                    // Discipline net declaration: e.g. `electrical d, g, s, b;` or `thermal t;`.
                    nets.push(self.parse_net_decl()?);
                }
                TokenKind::Semi => {
                    self.advance();
                }
                other => {
                    let span = self.peek().span;
                    return Err(self.err(
                        span,
                        format!("unexpected token {other:?} in module `{name}`"),
                    ));
                }
            }
        }
        let end = self.expect(&TokenKind::Endmodule, "`endmodule`")?.span;
        Ok(ModuleDecl {
            attributes,
            name,
            ports,
            port_decls,
            nets,
            branches,
            params,
            aliases,
            vars,
            functions,
            analog_blocks,
            span: start.merge(end),
        })
    }

    fn parse_port_decl(&mut self) -> Result<PortDecl> {
        let tok = self.advance();
        let direction = match tok.kind {
            TokenKind::Input => PortDirection::Input,
            TokenKind::Output => PortDirection::Output,
            TokenKind::Inout => PortDirection::Inout,
            _ => unreachable!(),
        };
        let start = tok.span;
        // Could be `inout electrical p, n;` OR `inout p, n;`.
        let (first, _) = self.expect_ident("port or discipline")?;
        let (discipline, mut names) = if matches!(self.peek().kind, TokenKind::Ident(_)) {
            let (pname, _) = self.expect_ident("port name")?;
            (Some(first), vec![pname])
        } else {
            (None, vec![first])
        };
        while self.eat(&TokenKind::Comma).is_some() {
            let (pname, _) = self.expect_ident("port name")?;
            names.push(pname);
        }
        let end = self.expect(&TokenKind::Semi, "`;`")?.span;
        Ok(PortDecl {
            direction,
            discipline,
            names,
            span: start.merge(end),
        })
    }

    fn parse_ground_decl(&mut self) -> Result<NetDecl> {
        let start = self.expect(&TokenKind::Ground, "`ground`")?.span;
        let mut names = vec![self.expect_ident("ground net")?.0];
        while self.eat(&TokenKind::Comma).is_some() {
            names.push(self.expect_ident("ground net")?.0);
        }
        let end = self.expect(&TokenKind::Semi, "`;`")?.span;
        Ok(NetDecl {
            discipline: "ground".to_owned(),
            is_ground: true,
            names,
            span: start.merge(end),
        })
    }

    fn parse_net_decl(&mut self) -> Result<NetDecl> {
        let (discipline, start) = self.expect_ident("discipline")?;
        let mut names = vec![self.expect_ident("net name")?.0];
        while self.eat(&TokenKind::Comma).is_some() {
            names.push(self.expect_ident("net name")?.0);
        }
        let end = self.expect(&TokenKind::Semi, "`;`")?.span;
        Ok(NetDecl {
            discipline,
            is_ground: false,
            names,
            span: start.merge(end),
        })
    }

    fn parse_branch_decl(&mut self) -> Result<Vec<BranchDecl>> {
        let start = self.expect(&TokenKind::Branch, "`branch`")?.span;
        self.expect(&TokenKind::LParen, "`(`")?;
        let (pos, _) = self.expect_ident("branch positive node")?;
        let neg = if self.eat(&TokenKind::Comma).is_some() {
            Some(self.expect_ident("branch negative node")?.0)
        } else {
            None
        };
        self.expect(&TokenKind::RParen, "`)`")?;
        let mut names = vec![self.expect_ident("branch name")?];
        while self.eat(&TokenKind::Comma).is_some() {
            names.push(self.expect_ident("branch name")?);
        }
        let end = self.expect(&TokenKind::Semi, "`;`")?.span;
        Ok(names
            .into_iter()
            .map(|(name, _)| BranchDecl {
                name,
                pos: pos.clone(),
                neg: neg.clone(),
                span: start.merge(end),
            })
            .collect())
    }

    fn parse_param_decl(&mut self, mut attributes: Vec<Attribute>) -> Result<ParamDecl> {
        let kw = self.advance();
        let is_local = kw.kind == TokenKind::Localparam;
        let start = kw.span;
        // Optional attributes after `parameter`.
        attributes.extend(self.parse_attributes()?);
        let ty = match self.peek().kind {
            TokenKind::Real => {
                self.advance();
                ParamType::Real
            }
            TokenKind::Integer => {
                self.advance();
                ParamType::Integer
            }
            TokenKind::StringKw => {
                self.advance();
                ParamType::String
            }
            _ => ParamType::Real,
        };
        let (name, _) = self.expect_ident("parameter name")?;
        self.expect(&TokenKind::Eq, "`=`")?;
        let default = self.parse_expr()?;
        let mut bounds = Vec::new();
        loop {
            attributes.extend(self.parse_attributes()?);
            let kind = match self.peek().kind {
                TokenKind::From => {
                    self.advance();
                    BoundKind::From
                }
                TokenKind::Exclude => {
                    self.advance();
                    BoundKind::Exclude
                }
                _ => break,
            };
            bounds.push(self.parse_range_bound(kind)?);
        }
        attributes.extend(self.parse_attributes()?);
        let end = self.expect(&TokenKind::Semi, "`;`")?.span;
        Ok(ParamDecl {
            attributes,
            ty,
            is_local,
            name,
            default,
            bounds,
            span: start.merge(end),
        })
    }

    fn parse_range_bound(&mut self, kind: BoundKind) -> Result<RangeBound> {
        let start = self.peek().span;
        // For `exclude`, a leading `(` may either open an excluded interval `(a:b)` or parenthesize
        // a single excluded expression such as `exclude (-1.0)` (also emitted by canonical round-trip).
        if kind == BoundKind::Exclude && self.check(&TokenKind::LParen) {
            let saved_pos = self.pos;
            self.advance();
            if let Ok(lower) = self.parse_range_endpoint()
                && self.eat(&TokenKind::Colon).is_some()
            {
                let upper = self.parse_range_endpoint()?;
                let close_tok = self.peek();
                let upper_inclusive = match close_tok.kind {
                    TokenKind::RBracket => {
                        self.advance();
                        true
                    }
                    TokenKind::RParen => {
                        self.advance();
                        false
                    }
                    _ => {
                        return Err(self.err(
                            close_tok.span,
                            format!(
                                "expected `)` or `]` closing range bound, found {:?}",
                                close_tok.kind
                            ),
                        ));
                    }
                };
                return Ok(RangeBound {
                    kind,
                    lower,
                    lower_inclusive: false,
                    upper,
                    upper_inclusive,
                    is_single: false,
                    span: start.merge(close_tok.span),
                });
            }
            // Backtrack and parse as single-value expression `exclude (expr)`.
            self.pos = saved_pos;
            let ep = self.parse_range_endpoint()?;
            let end = match &ep {
                RangeEndpoint::Finite(e) => e.span,
                _ => start,
            };
            return Ok(RangeBound {
                kind,
                lower: ep.clone(),
                lower_inclusive: true,
                upper: ep,
                upper_inclusive: true,
                is_single: true,
                span: start.merge(end),
            });
        }
        if matches!(self.peek().kind, TokenKind::LParen | TokenKind::LBracket) {
            let lower_inclusive = self.advance().kind == TokenKind::LBracket;
            let lower = self.parse_range_endpoint()?;
            self.expect(&TokenKind::Colon, "`:`")?;
            let upper = self.parse_range_endpoint()?;
            let close_tok = self.peek();
            let upper_inclusive = match close_tok.kind {
                TokenKind::RBracket => {
                    self.advance();
                    true
                }
                TokenKind::RParen => {
                    self.advance();
                    false
                }
                _ => {
                    return Err(self.err(
                        close_tok.span,
                        format!(
                            "expected `)` or `]` closing range bound, found {:?}",
                            close_tok.kind
                        ),
                    ));
                }
            };
            let end = close_tok.span;
            Ok(RangeBound {
                kind,
                lower,
                lower_inclusive,
                upper,
                upper_inclusive,
                is_single: false,
                span: start.merge(end),
            })
        } else if kind == BoundKind::Exclude {
            let ep = self.parse_range_endpoint()?;
            let end = match &ep {
                RangeEndpoint::Finite(e) => e.span,
                _ => start,
            };
            Ok(RangeBound {
                kind,
                lower: ep.clone(),
                lower_inclusive: true,
                upper: ep,
                upper_inclusive: true,
                is_single: true,
                span: start.merge(end),
            })
        } else {
            Err(self.err(start, "expected `(` or `[` starting `from` range interval"))
        }
    }

    fn parse_range_endpoint(&mut self) -> Result<RangeEndpoint> {
        if self.eat(&TokenKind::Inf).is_some() {
            return Ok(RangeEndpoint::PosInf);
        }
        if self.check(&TokenKind::Plus) && self.peek_n(1).kind == TokenKind::Inf {
            self.advance();
            self.advance();
            return Ok(RangeEndpoint::PosInf);
        }
        if self.check(&TokenKind::Minus) && self.peek_n(1).kind == TokenKind::Inf {
            self.advance();
            self.advance();
            return Ok(RangeEndpoint::NegInf);
        }
        Ok(RangeEndpoint::Finite(self.parse_expr()?))
    }

    fn parse_aliasparam_decl(&mut self) -> Result<AliasParamDecl> {
        let start = self.expect(&TokenKind::Aliasparam, "`aliasparam`")?.span;
        let (alias, _) = self.expect_ident("alias parameter name")?;
        self.expect(&TokenKind::Eq, "`=`")?;
        let (target, _) = self.expect_ident("target parameter name")?;
        let end = self.expect(&TokenKind::Semi, "`;`")?.span;
        Ok(AliasParamDecl {
            alias,
            target,
            span: start.merge(end),
        })
    }

    fn parse_var_decl(&mut self, attributes: Vec<Attribute>) -> Result<VarDecl> {
        let tok = self.advance();
        let ty = match tok.kind {
            TokenKind::Real => VarType::Real,
            TokenKind::Integer => VarType::Integer,
            _ => unreachable!(),
        };
        let start = tok.span;
        let mut decls = Vec::new();
        loop {
            let (name, nspan) = self.expect_ident("variable name")?;
            let (init, end_span) = if self.eat(&TokenKind::Eq).is_some() {
                let expr = self.parse_expr()?;
                let end = expr.span;
                (Some(expr), end)
            } else {
                (None, nspan)
            };
            decls.push(VarInit {
                name,
                init,
                span: nspan.merge(end_span),
            });
            if self.eat(&TokenKind::Comma).is_none() {
                break;
            }
        }
        let end = self.expect(&TokenKind::Semi, "`;`")?.span;
        Ok(VarDecl {
            attributes,
            ty,
            decls,
            span: start.merge(end),
        })
    }

    fn parse_analog_function(&mut self) -> Result<AnalogFunctionDecl> {
        let start = self.expect(&TokenKind::Analog, "`analog`")?.span;
        self.expect(&TokenKind::Function, "`function`")?;
        let ty = match self.peek().kind {
            TokenKind::Real => {
                self.advance();
                VarType::Real
            }
            TokenKind::Integer => {
                self.advance();
                VarType::Integer
            }
            _ => VarType::Real,
        };
        let (name, _) = self.expect_ident("analog function name")?;
        let mut params: Vec<AnalogFnParam> = Vec::new();

        // Optional ANSI-style parameter list: `analog function real foo(input real x, input real y);`
        if self.eat(&TokenKind::LParen).is_some() {
            if !self.check(&TokenKind::RParen) {
                loop {
                    let pstart = self.peek().span;
                    let direction = match self.peek().kind {
                        TokenKind::Input => {
                            self.advance();
                            PortDirection::Input
                        }
                        TokenKind::Output => {
                            self.advance();
                            PortDirection::Output
                        }
                        TokenKind::Inout => {
                            self.advance();
                            PortDirection::Inout
                        }
                        _ => PortDirection::Input,
                    };
                    let pty = match self.peek().kind {
                        TokenKind::Real => {
                            self.advance();
                            VarType::Real
                        }
                        TokenKind::Integer => {
                            self.advance();
                            VarType::Integer
                        }
                        _ => VarType::Real,
                    };
                    let (pname, pspan) = self.expect_ident("function parameter")?;
                    params.push(AnalogFnParam {
                        direction,
                        ty: pty,
                        name: pname,
                        span: pstart.merge(pspan),
                    });
                    if self.eat(&TokenKind::Comma).is_none() {
                        break;
                    }
                }
            }
            self.expect(&TokenKind::RParen, "`)`")?;
        }
        self.expect(&TokenKind::Semi, "`;`")?;

        // Classic Verilog-A header declarations: `input real x, y;`, `input x, y; real x, y; real tmp;`
        let mut vars: Vec<VarDecl> = Vec::new();
        loop {
            let decl_attrs = self.parse_attributes()?;
            match self.peek().kind {
                TokenKind::Input | TokenKind::Output | TokenKind::Inout => {
                    let dir_tok = self.advance();
                    let direction = match dir_tok.kind {
                        TokenKind::Input => PortDirection::Input,
                        TokenKind::Output => PortDirection::Output,
                        TokenKind::Inout => PortDirection::Inout,
                        _ => unreachable!(),
                    };
                    let dstart = dir_tok.span;
                    let explicit_ty = match self.peek().kind {
                        TokenKind::Real => {
                            self.advance();
                            Some(VarType::Real)
                        }
                        TokenKind::Integer => {
                            self.advance();
                            Some(VarType::Integer)
                        }
                        _ => None,
                    };
                    let mut pnames = vec![self.expect_ident("function parameter")?.0];
                    while self.eat(&TokenKind::Comma).is_some() {
                        pnames.push(self.expect_ident("function parameter")?.0);
                    }
                    let dend = self.expect(&TokenKind::Semi, "`;`")?.span;
                    let pspan = dstart.merge(dend);
                    for pname in pnames {
                        if let Some(existing) = params.iter_mut().find(|p| p.name == pname) {
                            existing.direction = direction;
                            if let Some(ty) = explicit_ty {
                                existing.ty = ty;
                            }
                        } else {
                            params.push(AnalogFnParam {
                                direction,
                                ty: explicit_ty.unwrap_or(VarType::Real),
                                name: pname,
                                span: pspan,
                            });
                        }
                    }
                }
                TokenKind::Real | TokenKind::Integer => {
                    let vdecl = self.parse_var_decl(decl_attrs)?;
                    // If a variable matches an already-declared formal parameter, update its type;
                    // otherwise keep it as a local variable.
                    let mut remaining = Vec::new();
                    for init in vdecl.decls {
                        if let Some(p) = params.iter_mut().find(|p| p.name == init.name) {
                            p.ty = vdecl.ty;
                        } else {
                            remaining.push(init);
                        }
                    }
                    if !remaining.is_empty() {
                        vars.push(VarDecl {
                            attributes: vdecl.attributes,
                            ty: vdecl.ty,
                            decls: remaining,
                            span: vdecl.span,
                        });
                    }
                }
                _ => break,
            }
        }

        let body = Box::new(self.parse_stmt()?);
        let end = self.expect(&TokenKind::Endfunction, "`endfunction`")?.span;
        Ok(AnalogFunctionDecl {
            ty,
            name,
            params,
            vars,
            body,
            span: start.merge(end),
        })
    }

    fn parse_stmt(&mut self) -> Result<Stmt> {
        // Consume optional statement-level attributes `(* ... *)`.
        let _attrs = self.parse_attributes()?;
        match &self.peek().kind {
            TokenKind::Begin => self.parse_block(),
            TokenKind::If => self.parse_if(),
            TokenKind::While => self.parse_while(),
            TokenKind::For => self.parse_for(),
            TokenKind::Case => self.parse_case(),
            TokenKind::Semi => {
                let span = self.advance().span;
                Ok(Stmt::Empty { span })
            }
            _ => self.parse_simple_stmt(true),
        }
    }

    fn parse_block(&mut self) -> Result<Stmt> {
        let start = self.expect(&TokenKind::Begin, "`begin`")?.span;
        let label = if self.eat(&TokenKind::Colon).is_some() {
            Some(self.expect_ident("block label")?.0)
        } else {
            None
        };
        let mut vars = Vec::new();
        while matches!(self.peek().kind, TokenKind::Real | TokenKind::Integer) {
            vars.push(self.parse_var_decl(Vec::new())?);
        }
        let mut stmts = Vec::new();
        while !self.check(&TokenKind::End) && !self.check(&TokenKind::Eof) {
            stmts.push(self.parse_stmt()?);
        }
        let end = self.expect(&TokenKind::End, "`end`")?.span;
        Ok(Stmt::Block {
            label,
            vars,
            stmts,
            span: start.merge(end),
        })
    }

    fn parse_if(&mut self) -> Result<Stmt> {
        let start = self.expect(&TokenKind::If, "`if`")?.span;
        self.expect(&TokenKind::LParen, "`(`")?;
        let cond = self.parse_expr()?;
        self.expect(&TokenKind::RParen, "`)`")?;
        let then_branch = Box::new(self.parse_stmt()?);
        let (else_branch, end) = if self.eat(&TokenKind::Else).is_some() {
            let eb = Box::new(self.parse_stmt()?);
            let s = eb.span();
            (Some(eb), s)
        } else {
            (None, then_branch.span())
        };
        Ok(Stmt::If {
            cond,
            then_branch,
            else_branch,
            span: start.merge(end),
        })
    }

    fn parse_while(&mut self) -> Result<Stmt> {
        let start = self.expect(&TokenKind::While, "`while`")?.span;
        self.expect(&TokenKind::LParen, "`(`")?;
        let cond = self.parse_expr()?;
        self.expect(&TokenKind::RParen, "`)`")?;
        let body = Box::new(self.parse_stmt()?);
        let end = body.span();
        Ok(Stmt::While {
            cond,
            body,
            span: start.merge(end),
        })
    }

    fn parse_for(&mut self) -> Result<Stmt> {
        let start = self.expect(&TokenKind::For, "`for`")?.span;
        self.expect(&TokenKind::LParen, "`(`")?;
        let init = if self.check(&TokenKind::Semi) {
            None
        } else {
            Some(Box::new(self.parse_simple_stmt(false)?))
        };
        self.expect(&TokenKind::Semi, "`;`")?;
        let cond = if self.check(&TokenKind::Semi) {
            None
        } else {
            Some(self.parse_expr()?)
        };
        self.expect(&TokenKind::Semi, "`;`")?;
        let step = if self.check(&TokenKind::RParen) {
            None
        } else {
            Some(Box::new(self.parse_simple_stmt(false)?))
        };
        self.expect(&TokenKind::RParen, "`)`")?;
        let body = Box::new(self.parse_stmt()?);
        let end = body.span();
        Ok(Stmt::For {
            init,
            cond,
            step,
            body,
            span: start.merge(end),
        })
    }

    fn parse_case(&mut self) -> Result<Stmt> {
        let start = self.expect(&TokenKind::Case, "`case`")?.span;
        self.expect(&TokenKind::LParen, "`(`")?;
        let expr = self.parse_expr()?;
        self.expect(&TokenKind::RParen, "`)`")?;
        let mut arms = Vec::new();
        let mut default = None;
        while !self.check(&TokenKind::Endcase) && !self.check(&TokenKind::Eof) {
            if self.eat(&TokenKind::Default).is_some() {
                let _ = self.eat(&TokenKind::Colon);
                default = Some(Box::new(self.parse_stmt()?));
            } else {
                let mut pats = vec![self.parse_expr()?];
                while self.eat(&TokenKind::Comma).is_some() {
                    pats.push(self.parse_expr()?);
                }
                self.expect(&TokenKind::Colon, "`:`")?;
                let body = self.parse_stmt()?;
                arms.push((pats, body));
            }
        }
        let end = self.expect(&TokenKind::Endcase, "`endcase`")?.span;
        Ok(Stmt::Case {
            expr,
            arms,
            default,
            span: start.merge(end),
        })
    }

    /// Parse an assignment, branch contribution (`I(p,n) <+ expr;`), or expression statement.
    fn parse_simple_stmt(&mut self, expect_semi: bool) -> Result<Stmt> {
        // Assignment: `ident (= | += | -= | *= | /=) expr`
        if let TokenKind::Ident(_) = &self.peek().kind {
            let assign_op = match self.peek_n(1).kind {
                TokenKind::Eq => Some(AssignOp::Assign),
                TokenKind::PlusEq => Some(AssignOp::AddAssign),
                TokenKind::MinusEq => Some(AssignOp::SubAssign),
                TokenKind::StarEq => Some(AssignOp::MulAssign),
                TokenKind::SlashEq => Some(AssignOp::DivAssign),
                _ => None,
            };
            if let Some(op) = assign_op {
                let (target, start) = self.expect_ident("assignment target")?;
                self.advance(); // consume operator
                let value = self.parse_expr()?;
                let end = if expect_semi {
                    self.expect(&TokenKind::Semi, "`;`")?.span
                } else {
                    value.span
                };
                return Ok(Stmt::Assign {
                    target,
                    op,
                    value,
                    span: start.merge(end),
                });
            }
        }

        // Parse LHS expression; if followed by `<+`, validate branch access target `Nature(pos [, neg])`.
        let lhs = self.parse_expr()?;
        if self.eat(&TokenKind::Contribute).is_some() {
            let (nature, target) = match lhs.kind {
                ExprKind::Call { callee, args } if args.len() == 1 || args.len() == 2 => {
                    let pos = match &args[0].kind {
                        ExprKind::Ident(s) => s.clone(),
                        _ => {
                            return Err(self.err(
                                args[0].span,
                                "branch contribution terminal must be an identifier",
                            ));
                        }
                    };
                    let neg = if args.len() == 2 {
                        match &args[1].kind {
                            ExprKind::Ident(s) => Some(s.clone()),
                            _ => {
                                return Err(self.err(
                                    args[1].span,
                                    "branch contribution negative terminal must be an identifier",
                                ));
                            }
                        }
                    } else {
                        None
                    };
                    (callee, BranchAccess { pos, neg })
                }
                _ => {
                    return Err(self.err(
                        lhs.span,
                        "left-hand side of `<+` must be a branch access such as `I(p, n)` or `V(br)`",
                    ));
                }
            };
            let value = self.parse_expr()?;
            let end = if expect_semi {
                self.expect(&TokenKind::Semi, "`;`")?.span
            } else {
                value.span
            };
            return Ok(Stmt::Contribute {
                nature,
                target,
                value,
                span: lhs.span.merge(end),
            });
        }

        let end = if expect_semi {
            self.expect(&TokenKind::Semi, "`;`")?.span
        } else {
            lhs.span
        };
        Ok(Stmt::ExprStmt {
            span: lhs.span.merge(end),
            expr: lhs,
        })
    }

    fn parse_expr(&mut self) -> Result<Expr> {
        self.parse_expr_bp(0)
    }

    /// Pratt expression parser implementing IEEE 1364-2005 Verilog-A operator precedence.
    fn parse_expr_bp(&mut self, min_bp: u8) -> Result<Expr> {
        let mut lhs = self.parse_prefix()?;

        loop {
            // Ternary `cond ? then : else` (lowest precedence = 2, right-associative).
            if self.check(&TokenKind::Question) {
                let (l_bp, r_bp) = (2u8, 1u8);
                if l_bp < min_bp {
                    break;
                }
                self.advance();
                let then_expr = self.parse_expr()?;
                self.expect(&TokenKind::Colon, "`:` in ternary expression")?;
                let else_expr = self.parse_expr_bp(r_bp)?;
                let span = lhs.span.merge(else_expr.span);
                lhs = Expr::new(
                    ExprKind::Ternary {
                        cond: Box::new(lhs),
                        then_expr: Box::new(then_expr),
                        else_expr: Box::new(else_expr),
                    },
                    span,
                );
                continue;
            }

            let Some((op, l_bp, r_bp)) = infix_binding_power(&self.peek().kind) else {
                break;
            };
            if l_bp < min_bp {
                break;
            }
            self.advance();
            let rhs = self.parse_expr_bp(r_bp)?;
            let span = lhs.span.merge(rhs.span);
            lhs = Expr::new(
                ExprKind::Binary {
                    op,
                    lhs: Box::new(lhs),
                    rhs: Box::new(rhs),
                },
                span,
            );
        }
        Ok(lhs)
    }

    fn parse_prefix(&mut self) -> Result<Expr> {
        let tok = self.peek();
        let unary = match tok.kind {
            TokenKind::Plus => Some(UnaryOp::Pos),
            TokenKind::Minus => Some(UnaryOp::Neg),
            TokenKind::Bang => Some(UnaryOp::Not),
            TokenKind::Tilde => Some(UnaryOp::BitNot),
            _ => None,
        };
        if let Some(op) = unary {
            let start = self.advance().span;
            // Prefix unary binds tighter than `* /` (20) and looser than `**` (22) or equal;
            // using 21 makes `-a ** b` parse as `-(a ** b)` matching IEEE 1364 / Verilog-A.
            let expr = self.parse_expr_bp(21)?;
            let span = start.merge(expr.span);
            return Ok(Expr::new(
                ExprKind::Unary {
                    op,
                    expr: Box::new(expr),
                },
                span,
            ));
        }
        self.parse_primary()
    }

    fn parse_primary(&mut self) -> Result<Expr> {
        let tok = self.peek();
        match &tok.kind {
            TokenKind::RealLit(v) => {
                let val = *v;
                let span = self.advance().span;
                Ok(Expr::new(ExprKind::Real(val), span))
            }
            TokenKind::IntLit(i) => {
                let val = *i;
                let span = self.advance().span;
                Ok(Expr::new(ExprKind::Int(val), span))
            }
            TokenKind::StringLit(s) => {
                let val = s.clone();
                let span = self.advance().span;
                Ok(Expr::new(ExprKind::Str(val), span))
            }
            TokenKind::Inf => {
                let span = self.advance().span;
                Ok(Expr::new(ExprKind::Inf, span))
            }
            TokenKind::Ident(name) => {
                let id = name.clone();
                let start = self.advance().span;
                if self.eat(&TokenKind::LParen).is_some() {
                    let (args, end) = self.parse_arg_list()?;
                    Ok(Expr::new(
                        ExprKind::Call { callee: id, args },
                        start.merge(end),
                    ))
                } else {
                    Ok(Expr::new(ExprKind::Ident(id), start))
                }
            }
            TokenKind::SysIdent(name) => {
                let sys = name.clone();
                let start = self.advance().span;
                if self.eat(&TokenKind::LParen).is_some() {
                    let (args, end) = self.parse_arg_list()?;
                    Ok(Expr::new(
                        ExprKind::SysCall { name: sys, args },
                        start.merge(end),
                    ))
                } else {
                    Ok(Expr::new(
                        ExprKind::SysCall {
                            name: sys,
                            args: Vec::new(),
                        },
                        start,
                    ))
                }
            }
            TokenKind::LParen => {
                let start = self.advance().span;
                let inner = self.parse_expr()?;
                let end = self.expect(&TokenKind::RParen, "`)`")?.span;
                Ok(Expr::new(inner.kind, start.merge(end)))
            }
            other => Err(self.err(tok.span, format!("expected expression, found {other:?}"))),
        }
    }

    fn parse_arg_list(&mut self) -> Result<(Vec<Expr>, Span)> {
        let mut args = Vec::new();
        if let Some(rp) = self.eat(&TokenKind::RParen) {
            return Ok((args, rp.span));
        }
        loop {
            args.push(self.parse_expr()?);
            if self.eat(&TokenKind::Comma).is_none() {
                break;
            }
        }
        let end = self.expect(&TokenKind::RParen, "`)`")?.span;
        Ok((args, end))
    }
}

/// Precedence table `(BinaryOp, left_bp, right_bp)` matching IEEE 1364-2005 Verilog-A.
fn infix_binding_power(kind: &TokenKind) -> Option<(BinaryOp, u8, u8)> {
    match kind {
        TokenKind::PipePipe => Some((BinaryOp::Or, 4, 5)),
        TokenKind::AmpAmp => Some((BinaryOp::And, 6, 7)),
        TokenKind::Pipe => Some((BinaryOp::BitOr, 8, 9)),
        TokenKind::Caret => Some((BinaryOp::BitXor, 10, 11)),
        TokenKind::Amp => Some((BinaryOp::BitAnd, 12, 13)),
        TokenKind::EqEq => Some((BinaryOp::Eq, 14, 15)),
        TokenKind::BangEq => Some((BinaryOp::Ne, 14, 15)),
        TokenKind::Lt => Some((BinaryOp::Lt, 16, 17)),
        TokenKind::Le => Some((BinaryOp::Le, 16, 17)),
        TokenKind::Gt => Some((BinaryOp::Gt, 16, 17)),
        TokenKind::Ge => Some((BinaryOp::Ge, 16, 17)),
        TokenKind::Shl => Some((BinaryOp::Shl, 17, 18)),
        TokenKind::Shr => Some((BinaryOp::Shr, 17, 18)),
        TokenKind::Plus => Some((BinaryOp::Add, 18, 19)),
        TokenKind::Minus => Some((BinaryOp::Sub, 18, 19)),
        TokenKind::Star => Some((BinaryOp::Mul, 20, 21)),
        TokenKind::Slash => Some((BinaryOp::Div, 20, 21)),
        TokenKind::Percent => Some((BinaryOp::Rem, 20, 21)),
        // `**` is right-associative and binds tighter than unary prefix (21).
        TokenKind::StarStar => Some((BinaryOp::Pow, 24, 23)),
        _ => None,
    }
}
