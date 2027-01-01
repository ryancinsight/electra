use super::*;
impl Parser<'_> {
    pub(super) fn parse_analog_function(&mut self) -> Result<AnalogFunctionDecl> {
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
        let mut directions = std::collections::BTreeSet::new();

        // Optional ANSI-style parameter list: `analog function real foo(input real x, input real y);`
        if self.eat(&TokenKind::LParen).is_some() {
            if !self.check(&TokenKind::RParen) {
                loop {
                    let pstart = self.peek().span;
                    let explicit = matches!(
                        self.peek().kind,
                        TokenKind::Input | TokenKind::Inout | TokenKind::Output
                    );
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
                    if params.iter().any(|p| p.name == pname) {
                        return Err(self.err(pspan, "duplicate formal parameter"));
                    }
                    if explicit {
                        directions.insert(pname.clone());
                    }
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
            if let Some(a) = decl_attrs.first()
                && !matches!(self.peek().kind, TokenKind::Real | TokenKind::Integer)
            {
                return Err(self.err(a.span, "unsupported function attribute"));
            }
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
                        if !directions.insert(pname.clone()) {
                            return Err(self.err(pspan, "duplicate formal direction"));
                        }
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
                            if init.init.is_some() || !vdecl.attributes.is_empty() {
                                return Err(self.err(
                                    init.span,
                                    "unsupported formal initializer or attribute",
                                ));
                            }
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
}
