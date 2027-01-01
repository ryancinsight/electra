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
///
/// Require a unique terminal EOF. Limit compact-model trees to 64 nested statements
/// and operators combined, with room for grouping in their canonical spelling.
pub fn parse_tokens(tokens: &[Token], map: &SourceMap, source: &str) -> Result<SourceFile> {
    // Progress invariant: advance consumes every non-EOF token. The last token is
    // the unique sentinel, so neither out-of-bounds lookahead nor silent truncation is possible.
    let invalid = |span| {
        Diagnostic::new(
            DiagnosticKind::Parser,
            span,
            "expected exactly one terminal EOF",
        )
        .with_source_map(map, source)
    };
    let Some((last, body)) = tokens.split_last() else {
        return Err(invalid(Span::point(0)));
    };
    if last.kind != TokenKind::Eof {
        return Err(invalid(Span::point(source.len())));
    }
    if let Some(early) = body.iter().find(|t| t.kind == TokenKind::Eof) {
        return Err(invalid(early.span));
    }
    let mut parser = Parser {
        depth: 0,
        statement_depth: 0,
        height: 0,
        tokens,
        pos: 0,
        map,
        source,
    };
    parser.parse_source_file()
}

struct Parser<'a> {
    depth: usize,
    statement_depth: usize,
    // Height of the most recently parsed expression, including left-associated operators.
    height: usize,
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
                    if let Some(attr) = attrs.first() {
                        return Err(self.err(attr.span, "unexpected attribute"));
                    }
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
            if let Some(end) = self.eat(&TokenKind::AttrEnd) {
                return Err(self.err(end.span, "empty attribute list"));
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
                "domain" if domain.is_none() => domain = Some(val),
                "potential" if potential.is_none() => potential = Some(val),
                "flow" if flow.is_none() => flow = Some(val),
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
            if let Some(attr) = item_attrs.first()
                && !matches!(
                    self.peek().kind,
                    TokenKind::Parameter
                        | TokenKind::Localparam
                        | TokenKind::Real
                        | TokenKind::Integer
                )
            {
                return Err(self.err(attr.span, "unsupported module item attribute"));
            }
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

    // Bound active recursive syntax and left-associated tree spines independently.
    // A compact-model expression or statement may use up to 64 nested productions.
    fn nested<T>(&mut self, parse: impl FnOnce(&mut Self) -> Result<T>) -> Result<T> {
        // Canonical formatting adds one pair of parentheses per operator.
        // Each tree level needs at most two recursive calls plus one for the leaf.
        if self.depth > 2 * MAX_NESTING {
            return Err(self.err(self.peek().span, "syntax nesting limit exceeded"));
        }
        self.depth += 1;
        let result = parse(self);
        self.depth -= 1;
        result
    }
}
const MAX_NESTING: usize = 64;
mod declarations;
mod expressions;
mod functions;
mod statements;
