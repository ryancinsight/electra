use super::*;
impl Parser<'_> {
    pub(super) fn parse_stmt(&mut self) -> Result<Stmt> {
        if self.statement_depth >= MAX_NESTING {
            return Err(self.err(self.peek().span, "statement nesting limit exceeded"));
        }
        self.statement_depth += 1;
        let result = self.nested(Self::statement);
        self.statement_depth -= 1;
        result
    }
    fn statement(&mut self) -> Result<Stmt> {
        if let Some(a) = self.parse_attributes()?.first() {
            return Err(self.err(a.span, "unsupported statement attribute"));
        }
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

    pub(super) fn parse_block(&mut self) -> Result<Stmt> {
        let start = self.expect(&TokenKind::Begin, "`begin`")?.span;
        let label = if self.eat(&TokenKind::Colon).is_some() {
            Some(self.expect_ident("block label")?.0)
        } else {
            None
        };
        let mut vars = Vec::new();
        loop {
            let saved = self.pos;
            let attrs = self.parse_attributes()?;
            if matches!(self.peek().kind, TokenKind::Real | TokenKind::Integer) {
                vars.push(self.parse_var_decl(attrs)?);
            } else {
                self.pos = saved;
                break;
            }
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

    pub(super) fn parse_if(&mut self) -> Result<Stmt> {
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

    pub(super) fn parse_while(&mut self) -> Result<Stmt> {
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

    pub(super) fn parse_for(&mut self) -> Result<Stmt> {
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

    pub(super) fn parse_case(&mut self) -> Result<Stmt> {
        let start = self.expect(&TokenKind::Case, "`case`")?.span;
        self.expect(&TokenKind::LParen, "`(`")?;
        let expr = self.parse_expr()?;
        self.expect(&TokenKind::RParen, "`)`")?;
        let mut arms = Vec::new();
        let mut default = None;
        while !self.check(&TokenKind::Endcase) && !self.check(&TokenKind::Eof) {
            if let Some(tok) = self.eat(&TokenKind::Default) {
                if default.is_some() {
                    return Err(self.err(tok.span, "duplicate case default"));
                }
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
    pub(super) fn parse_simple_stmt(&mut self, expect_semi: bool) -> Result<Stmt> {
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
}
