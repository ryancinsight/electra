use super::*;
use std::collections::BTreeMap;

struct Formal {
    index: usize,
    directed: bool,
    typed: bool,
}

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
        let mut formals = BTreeMap::new();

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
                    let typed = matches!(self.peek().kind, TokenKind::Real | TokenKind::Integer);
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
                    if formals
                        .insert(
                            pname.clone(),
                            Formal {
                                index: params.len(),
                                directed: explicit,
                                typed,
                            },
                        )
                        .is_some()
                    {
                        return Err(self.err(pspan, "duplicate formal parameter"));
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
                        if let Some(entry) = formals.get_mut(&pname) {
                            if entry.directed {
                                return Err(self.err(pspan, "duplicate formal direction"));
                            }
                            entry.directed = true;
                            params[entry.index].direction = direction;
                            if let Some(ty) = explicit_ty {
                                if entry.typed {
                                    return Err(self.err(pspan, "duplicate formal type"));
                                }
                                entry.typed = true;
                                params[entry.index].ty = ty;
                            }
                        } else {
                            formals.insert(
                                pname.clone(),
                                Formal {
                                    index: params.len(),
                                    directed: true,
                                    typed: explicit_ty.is_some(),
                                },
                            );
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
                    vars.push(self.parse_var_decl(decl_attrs)?);
                }
                _ => break,
            }
        }

        // Resolve types only after collecting all directions. A preceding declaration
        // cannot silently become a local with the same name as a later input.
        for decl in &mut vars {
            for var in &decl.decls {
                if let Some(entry) = formals.get_mut(&var.name) {
                    if var.init.is_some() || !decl.attributes.is_empty() {
                        return Err(
                            self.err(var.span, "unsupported formal initializer or attribute")
                        );
                    }
                    if entry.typed {
                        return Err(self.err(var.span, "duplicate formal type"));
                    }
                    params[entry.index].ty = decl.ty;
                    entry.typed = true;
                }
            }
            decl.decls.retain(|var| !formals.contains_key(&var.name));
        }
        vars.retain(|decl| !decl.decls.is_empty());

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
