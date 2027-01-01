use super::*;
impl Parser<'_> {
    pub(super) fn parse_expr(&mut self) -> Result<Expr> {
        self.parse_expr_bp(0)
    }

    /// Pratt expression parser implementing IEEE 1364-2005 Verilog-A operator precedence.
    fn parse_expr_bp(&mut self, min_bp: u8) -> Result<Expr> {
        self.nested(|p| p.expression(min_bp))
    }
    fn expression(&mut self, min_bp: u8) -> Result<Expr> {
        let mut lhs = self.parse_prefix()?;
        let mut height = self.height;

        loop {
            // Ternary `cond ? then : else` (lowest precedence = 2, right-associative).
            if self.check(&TokenKind::Question) {
                let (l_bp, r_bp) = (2u8, 1u8);
                if l_bp < min_bp {
                    break;
                }
                self.advance();
                let then_expr = self.parse_expr()?;
                height = height.max(self.height);
                self.expect(&TokenKind::Colon, "`:` in ternary expression")?;
                let else_expr = self.parse_expr_bp(r_bp)?;
                let span = lhs.span.merge(else_expr.span);
                height = 1 + height.max(self.height);
                if self.statement_depth + height > MAX_NESTING {
                    return Err(self.err(span, "expression nesting limit exceeded"));
                }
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
            height = 1 + height.max(self.height);
            if self.statement_depth + height > MAX_NESTING {
                return Err(self.err(span, "expression nesting limit exceeded"));
            }
            lhs = Expr::new(
                ExprKind::Binary {
                    op,
                    lhs: Box::new(lhs),
                    rhs: Box::new(rhs),
                },
                span,
            );
        }
        self.height = height;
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
            // Verilog-AMS 2023 §4.2.2, Table 4-3: prefix outranks power.
            let expr = self.parse_expr_bp(25)?;
            self.increment_height()?;
            let span = start.merge(expr.span);
            return Ok(Expr::new(
                ExprKind::Unary {
                    op,
                    expr: Box::new(expr),
                },
                span,
            ));
        }
        self.height = 0;
        self.parse_primary()
    }

    fn increment_height(&mut self) -> Result<()> {
        self.height += 1;
        if self.statement_depth + self.height > MAX_NESTING {
            return Err(self.err(self.peek().span, "expression nesting limit exceeded"));
        }
        Ok(())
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
                    self.increment_height()?;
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
                    self.increment_height()?;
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
        let mut height = 0;
        if let Some(rp) = self.eat(&TokenKind::RParen) {
            return Ok((args, rp.span));
        }
        loop {
            args.push(self.parse_expr()?);
            height = height.max(self.height);
            if self.eat(&TokenKind::Comma).is_none() {
                break;
            }
        }
        let end = self.expect(&TokenKind::RParen, "`)`")?.span;
        self.height = height;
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
        // Only the conditional operator associates right to left.
        TokenKind::StarStar => Some((BinaryOp::Pow, 24, 25)),
        _ => None,
    }
}
