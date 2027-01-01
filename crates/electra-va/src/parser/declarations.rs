use super::*;
impl Parser<'_> {
    pub(super) fn parse_port_decl(&mut self) -> Result<PortDecl> {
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

    pub(super) fn parse_ground_decl(&mut self) -> Result<NetDecl> {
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

    pub(super) fn parse_net_decl(&mut self) -> Result<NetDecl> {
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

    pub(super) fn parse_branch_decl(&mut self) -> Result<Vec<BranchDecl>> {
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

    pub(super) fn parse_param_decl(&mut self, mut attributes: Vec<Attribute>) -> Result<ParamDecl> {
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

    pub(super) fn parse_range_bound(&mut self, kind: BoundKind) -> Result<RangeBound> {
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

    pub(super) fn parse_range_endpoint(&mut self) -> Result<RangeEndpoint> {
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

    pub(super) fn parse_aliasparam_decl(&mut self) -> Result<AliasParamDecl> {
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

    pub(super) fn parse_var_decl(&mut self, attributes: Vec<Attribute>) -> Result<VarDecl> {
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
}
