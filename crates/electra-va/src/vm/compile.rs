use super::*;
impl VaCompiledModule {
    /// Parse, semantically analyze, and compile the first `module` in `source`.
    pub fn compile_str(source: &str) -> Result<Self> {
        Self::compile_module_str(source, None)
    }

    /// Parse, semantically analyze, and compile an optionally named `module` in `source`.
    pub fn compile_module_str(source: &str, module_name: Option<&str>) -> Result<Self> {
        let ast = parse_str(source)?;
        let ir = lower_source_file(&ast, module_name)?;
        Ok(Self { ir: Arc::new(ir) })
    }

    /// Preprocess with `resolver`, parse, and compile the first (or named) `module` in `source`.
    pub fn compile_with_includes(
        source: &str,
        resolver: &dyn IncludeResolver,
        options: &PreprocOptions,
        module_name: Option<&str>,
    ) -> Result<Self> {
        let ast = parse_with_includes(source, resolver, options)?;
        let ir = lower_source_file(&ast, module_name)?;
        Ok(Self { ir: Arc::new(ir) })
    }

    /// Wrap an already-lowered [`VaModuleIr`].
    #[must_use]
    pub fn from_ir(ir: VaModuleIr) -> Self {
        Self { ir: Arc::new(ir) }
    }

    /// Access the underlying immutable [`VaModuleIr`].
    #[must_use]
    pub fn ir(&self) -> &VaModuleIr {
        &self.ir
    }

    /// Instantiate with default parameters at `temperature_k` (K) and `$mfactor = 1.0`.
    pub fn instantiate_default(&self, temperature_k: f64) -> Result<VaInstance> {
        self.instantiate_with_mfactor(temperature_k, 1.0, &[])
    }

    /// Instantiate at `temperature_k` (K) with parameter `overrides` (`$mfactor = 1.0`).
    pub fn instantiate(
        &self,
        temperature_k: f64,
        overrides: &[(&str, ParamValue)],
    ) -> Result<VaInstance> {
        self.instantiate_with_mfactor(temperature_k, 1.0, overrides)
    }

    /// Instantiate at `temperature_k` (K), explicit multiplicity `mfactor`, and `overrides`.
    pub fn instantiate_with_mfactor(
        &self,
        temperature_k: f64,
        mfactor: f64,
        overrides: &[(&str, ParamValue)],
    ) -> Result<VaInstance> {
        if !(temperature_k.is_finite() && temperature_k > 0.0) {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                Span::default(),
                format!("temperature must be finite and positive (K), got {temperature_k}"),
            ));
        }
        if !(mfactor.is_finite() && mfactor > 0.0) {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                Span::default(),
                format!("$mfactor must be finite and positive, got {mfactor}"),
            ));
        }

        let ir = &self.ir;
        if let Some(inst) = ir
            .eval_insts
            .iter()
            .chain(&ir.init_insts)
            .find(|inst| matches!(inst.op, Op::Abstime))
        {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                inst.span,
                "$abstime requires a solver clock, which is unavailable in voltage-only evaluation",
            ));
        }
        let mut name_to_idx: HashMap<&str, usize> =
            HashMap::with_capacity(ir.params.len() + ir.aliases.len());
        for (idx, p) in ir.params.iter().enumerate() {
            name_to_idx.insert(p.name.as_str(), idx);
        }
        for a in &ir.aliases {
            name_to_idx.insert(a.alias.as_str(), a.target.0 as usize);
        }

        let mut param_reals = vec![0.0; ir.params.len()];
        let mut param_ints = vec![0i64; ir.params.len()];
        let mut param_given = vec![false; ir.params.len()];
        for (idx, p) in ir.params.iter().enumerate() {
            match &p.default {
                ParamValue::Real(v) => param_reals[idx] = *v,
                ParamValue::Int(v) => param_ints[idx] = *v,
                ParamValue::Str(_) => {}
            }
        }

        for (raw_name, val) in overrides {
            let Some(&idx) = name_to_idx.get(*raw_name) else {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    Span::default(),
                    format!(
                        "unknown parameter override `{raw_name}` for module `{}`",
                        ir.name
                    ),
                ));
            };
            let decl = &ir.params[idx];
            if decl.is_local {
                return Err(Diagnostic::new(
                    DiagnosticKind::Semantic,
                    decl.span,
                    format!("cannot override `localparam` `{}`", decl.name),
                ));
            }
            match (decl.ty, val) {
                (ParamType::Real, ParamValue::Real(v)) => {
                    validate_param_bounds(&decl.name, *v, &decl.bounds, decl.span)?;
                    param_reals[idx] = *v;
                }
                (ParamType::Real, ParamValue::Int(v)) => {
                    let fv = *v as f64;
                    validate_param_bounds(&decl.name, fv, &decl.bounds, decl.span)?;
                    param_reals[idx] = fv;
                }
                (ParamType::Integer, ParamValue::Int(v)) => {
                    validate_param_bounds(&decl.name, *v as f64, &decl.bounds, decl.span)?;
                    param_ints[idx] = *v;
                }
                (ParamType::Integer, ParamValue::Real(v)) if v.is_finite() && v.fract() == 0.0 => {
                    validate_param_bounds(&decl.name, *v, &decl.bounds, decl.span)?;
                    param_ints[idx] = *v as i64;
                }
                (ParamType::String, ParamValue::Str(_)) => {}
                _ => {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        decl.span,
                        format!(
                            "type mismatch for parameter `{}` (expected {:?})",
                            decl.name, decl.ty
                        ),
                    ));
                }
            }
            param_given[idx] = true;
        }

        let init_state = run_init_insts(
            ir,
            temperature_k,
            mfactor,
            &param_reals,
            &param_ints,
            &param_given,
        )?;

        let mut branch_r_ref = Vec::with_capacity(ir.branches.len());
        for br in &ir.branches {
            let r = match br.r_ref_init {
                Some(vid) => {
                    let meta = ir.values[vid.0 as usize];
                    if meta.bias == BiasClass::Init {
                        let v = init_state.reals[meta.bank_index as usize];
                        if v.is_finite() && v > 0.0 {
                            v
                        } else {
                            DEFAULT_FLOW_R_REF
                        }
                    } else {
                        br.r_ref
                    }
                }
                None => br.r_ref,
            };
            let r_final = if r.is_finite() && r > 0.0 {
                r
            } else {
                DEFAULT_FLOW_R_REF
            };
            branch_r_ref.push(r_final);
        }

        let mut resolved_limits = Vec::with_capacity(ir.limit_hooks.len());
        for hook in &ir.limit_hooks {
            let arg1 = hook
                .arg1_init
                .map(|vid| init_state.reals[ir.values[vid.0 as usize].bank_index as usize])
                .filter(|v| {
                    v.is_finite()
                        && match hook.kind {
                            LimitKind::PnjLim => *v > 0.0,
                            LimitKind::FetLim | LimitKind::LimVds => true,
                        }
                })
                .unwrap_or(hook.arg1_fallback);
            let arg2 = hook
                .arg2_init
                .map(|vid| init_state.reals[ir.values[vid.0 as usize].bank_index as usize])
                .filter(|v| v.is_finite())
                .unwrap_or(hook.arg2_fallback);
            resolved_limits.push(ResolvedLimitHook {
                kind: hook.kind,
                pos: hook.pos.0 as usize,
                neg: hook.neg.0 as usize,
                arg1,
                arg2,
            });
        }

        Ok(VaInstance {
            ir: Arc::clone(&self.ir),
            temperature_k,
            mfactor,
            param_reals,
            param_ints,
            param_given,
            init_reals: init_state.reals,
            init_ints: init_state.ints,
            init_bools: init_state.bools,
            init_local_reals: init_state.local_reals,
            init_local_ints: init_state.local_ints,
            init_local_bools: init_state.local_bools,
            branch_r_ref,
            resolved_limits,
        })
    }
}
