use super::*;

impl<'a> Lowerer<'a> {
    pub(super) fn inline_analog_function(
        &mut self,
        fn_decl: &'a AnalogFunctionDecl,
        args: &[Expr],
        span: Span,
    ) -> Result<AffineVal> {
        if self.call_stack.iter().any(|n| n == &fn_decl.name) {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!(
                    "recursive `analog function` call to `{}` is not supported",
                    fn_decl.name
                ),
            ));
        }
        if args.len() != fn_decl.params.len() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!(
                    "`analog function` `{}` expects {} arguments, got {}",
                    fn_decl.name,
                    fn_decl.params.len(),
                    args.len()
                ),
            ));
        }

        // Evaluate actual arguments in the caller's scope before switching lexical frame.
        let mut arg_vals = Vec::with_capacity(args.len());
        let mut all_args_init = self.cf_depth == 0;
        for (arg_expr, param) in args.iter().zip(&fn_decl.params) {
            let av = self.lower_expr(arg_expr)?;
            self.reject_ddt_or_noise(&av, arg_expr.span, &fn_decl.name)?;
            let v = match param.ty {
                VarType::Real => self.ensure_real(av.val, arg_expr.span)?,
                VarType::Integer => self.ensure_int(av.val, arg_expr.span)?,
            };
            if self.val_bias(v) != BiasClass::Init {
                all_args_init = false;
            }
            arg_vals.push(v);
        }

        let prev_base = self.fn_scope_base;
        let prev_in_fn = self.in_analog_function;
        self.call_stack.push(fn_decl.name.clone());
        self.fn_scope_base = self.scopes.len();
        self.in_analog_function = true;

        let mut fn_scope: HashMap<String, VarSlot> = HashMap::new();
        let ret_ty = match fn_decl.ty {
            VarType::Real => ValueType::Real,
            VarType::Integer => ValueType::Int,
        };
        let ret_local = self.alloc_local(format!("{}$ret", fn_decl.name), ret_ty);
        let init_zero = match ret_ty {
            ValueType::Real => self.const_real(0.0, fn_decl.span),
            ValueType::Int => self.const_int(0, fn_decl.span),
            ValueType::Bool => unreachable!(),
        };
        self.emit_effect(
            all_args_init,
            Op::StoreLocal {
                local: ret_local,
                value: init_zero,
            },
            fn_decl.span,
        );
        fn_scope.insert(
            fn_decl.name.clone(),
            VarSlot {
                ty: ret_ty,
                slot: ret_local,
                q_slot: None,
                has_ddt: false,
                bias: if self.cf_bias_depth > 0 {
                    BiasClass::Bias
                } else {
                    BiasClass::Init
                },
                const_init_val: None,
                written_in_eval: !all_args_init,
                read_in_eval: false,
                static_const_zero: false,
            },
        );

        for (param, val) in fn_decl.params.iter().zip(arg_vals) {
            let pty = match param.ty {
                VarType::Real => ValueType::Real,
                VarType::Integer => ValueType::Int,
            };
            let plocal = self.alloc_local(format!("{}${}", fn_decl.name, param.name), pty);
            let p_init = all_args_init && self.val_bias(val) == BiasClass::Init;
            self.emit_effect(
                p_init,
                Op::StoreLocal {
                    local: plocal,
                    value: val,
                },
                param.span,
            );
            fn_scope.insert(
                param.name.clone(),
                VarSlot {
                    ty: pty,
                    slot: plocal,
                    q_slot: None,
                    has_ddt: false,
                    bias: if self.val_is_bias_dep(val) {
                        BiasClass::Bias
                    } else {
                        BiasClass::Init
                    },
                    const_init_val: p_init.then_some(val),
                    written_in_eval: !p_init,
                    read_in_eval: false,
                    static_const_zero: pty == ValueType::Real && self.is_const_zero(val),
                },
            );
        }

        self.scopes.push(fn_scope);
        for vd in &fn_decl.vars {
            self.declare_vars(vd)?;
        }
        self.lower_stmt(&fn_decl.body)?;

        let ret_slot = self.scopes[self.fn_scope_base]
            .get(&fn_decl.name)
            .expect("return slot exists")
            .clone();
        self.scopes.pop();
        self.fn_scope_base = prev_base;
        self.in_analog_function = prev_in_fn;
        self.call_stack.pop();

        let res = if let Some(cid) = ret_slot.const_init_val {
            cid
        } else {
            let placement = if ret_slot.written_in_eval {
                BiasClass::Bias
            } else {
                ret_slot.bias
            };
            self.emit_val_with_dep(
                ret_ty,
                placement,
                ret_slot.bias == BiasClass::Bias,
                Op::LoadLocal(ret_local),
                span,
                None,
            )
        };
        Ok(AffineVal::pure(res))
    }

    pub(super) fn lower_syscall(
        &mut self,
        name: &str,
        args: &[Expr],
        span: Span,
    ) -> Result<AffineVal> {
        match name {
            "temperature" => {
                if !args.is_empty() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "`$temperature` takes no arguments",
                    ));
                }
                Ok(AffineVal::pure(self.emit_val(
                    ValueType::Real,
                    BiasClass::Init,
                    Op::Temperature,
                    span,
                    None,
                )))
            }
            "vt" => match args {
                [] => Ok(AffineVal::pure(self.emit_val(
                    ValueType::Real,
                    BiasClass::Init,
                    Op::Vt,
                    span,
                    None,
                ))),
                [t_expr] => {
                    let av = self.lower_expr(t_expr)?;
                    self.reject_ddt_or_noise(&av, t_expr.span, "`$vt`")?;
                    let tv = self.ensure_real(av.val, t_expr.span)?;
                    Ok(AffineVal::pure(self.emit_val(
                        ValueType::Real,
                        self.val_bias(tv),
                        Op::VtAt(tv),
                        span,
                        None,
                    )))
                }
                _ => Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    span,
                    format!("`$vt` expects 0 or 1 arguments, got {}", args.len()),
                )),
            },
            "mfactor" => {
                if !args.is_empty() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "`$mfactor` takes no arguments",
                    ));
                }
                Ok(AffineVal::pure(self.emit_val(
                    ValueType::Real,
                    BiasClass::Init,
                    Op::Mfactor,
                    span,
                    None,
                )))
            }
            "abstime" => {
                if !args.is_empty() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "`$abstime` takes no arguments",
                    ));
                }
                Ok(AffineVal::pure(self.emit_val(
                    ValueType::Real,
                    BiasClass::Bias,
                    Op::Abstime,
                    span,
                    None,
                )))
            }
            "param_given" => {
                if args.len() != 1 {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "`$param_given` expects 1 parameter identifier argument",
                    ));
                }
                let ExprKind::Ident(pname) = &args[0].kind else {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        args[0].span,
                        "`$param_given` expects a parameter identifier",
                    ));
                };
                let Some(&pid) = self.param_map.get(pname) else {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        args[0].span,
                        format!("unknown parameter `{pname}` in `$param_given`"),
                    ));
                };
                Ok(AffineVal::pure(self.emit_val(
                    ValueType::Bool,
                    BiasClass::Init,
                    Op::ParamGiven(pid),
                    span,
                    None,
                )))
            }
            "limit" => self.lower_limit(args, span),
            _ => Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!("unsupported system function `${name}`"),
            )),
        }
    }
}
