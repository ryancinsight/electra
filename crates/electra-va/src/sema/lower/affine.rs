use super::*;

impl Lowerer<'_> {
    pub(super) fn combine_binary_affine(
        &mut self,
        op: BinaryOp,
        la: AffineVal,
        ra: AffineVal,
        span: Span,
    ) -> Result<AffineVal> {
        match op {
            BinaryOp::Add | BinaryOp::Sub => {
                let both_int = self.val_type(la.val) == ValueType::Int
                    && self.val_type(ra.val) == ValueType::Int
                    && la.ddt.is_none()
                    && ra.ddt.is_none()
                    && la.noise.is_empty()
                    && ra.noise.is_empty();
                let s = if both_int {
                    let iop = if op == BinaryOp::Add {
                        BinaryIntOp::Add
                    } else {
                        BinaryIntOp::Sub
                    };
                    let bias = self.combine_bias(la.val, ra.val);
                    self.emit_val(
                        ValueType::Int,
                        bias,
                        Op::BinaryInt(iop, la.val, ra.val),
                        span,
                        None,
                    )
                } else {
                    let lr = self.ensure_real(la.val, span)?;
                    let rr = self.ensure_real(ra.val, span)?;
                    // Preserve signed arithmetic zeros (observable through atan2).
                    let l_zero =
                        (la.ddt.is_some() || !la.noise.is_empty()) && self.is_const_zero(lr);
                    let r_zero =
                        (ra.ddt.is_some() || !ra.noise.is_empty()) && self.is_const_zero(rr);
                    if l_zero && r_zero {
                        lr
                    } else if op == BinaryOp::Add && l_zero {
                        rr
                    } else if r_zero {
                        lr
                    } else if op == BinaryOp::Sub && l_zero {
                        let dep = self.single_branch_dep[rr.0 as usize];
                        self.emit_val(
                            ValueType::Real,
                            self.val_bias(rr),
                            Op::UnaryReal(UnaryRealOp::Neg, rr),
                            span,
                            dep,
                        )
                    } else {
                        let rop = if op == BinaryOp::Add {
                            BinaryRealOp::Add
                        } else {
                            BinaryRealOp::Sub
                        };
                        let bias = self.combine_bias(lr, rr);
                        let dep = self.combine_branch_dep(lr, rr);
                        self.emit_val(
                            ValueType::Real,
                            bias,
                            Op::BinaryReal(rop, lr, rr),
                            span,
                            dep,
                        )
                    }
                };
                let ddt = match (la.ddt, ra.ddt) {
                    (None, None) => None,
                    (Some(lq), None) => Some(lq),
                    (None, Some(rq)) => Some(if op == BinaryOp::Add {
                        rq
                    } else {
                        self.emit_val(
                            ValueType::Real,
                            self.val_bias(rq),
                            Op::UnaryReal(UnaryRealOp::Neg, rq),
                            span,
                            None,
                        )
                    }),
                    (Some(lq), Some(rq)) => {
                        let rop = if op == BinaryOp::Add {
                            BinaryRealOp::Add
                        } else {
                            BinaryRealOp::Sub
                        };
                        let bias = self.combine_bias(lq, rq);
                        Some(self.emit_val(
                            ValueType::Real,
                            bias,
                            Op::BinaryReal(rop, lq, rq),
                            span,
                            None,
                        ))
                    }
                };
                let mut noise = la.noise;
                noise.extend(ra.noise);
                Ok(AffineVal { val: s, ddt, noise })
            }
            BinaryOp::Mul => {
                if la.ddt.is_some() && ra.ddt.is_some() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "illegal product of two `ddt(...)` expressions",
                    ));
                }
                if !la.noise.is_empty() && !ra.noise.is_empty() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "cannot multiply two noise sources together",
                    ));
                }
                if !la.noise.is_empty() && ra.ddt.is_some()
                    || !ra.noise.is_empty() && la.ddt.is_some()
                {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "cannot multiply a noise source by a `ddt(...)` expression",
                    ));
                }

                let both_int = self.val_type(la.val) == ValueType::Int
                    && self.val_type(ra.val) == ValueType::Int
                    && la.ddt.is_none()
                    && ra.ddt.is_none()
                    && la.noise.is_empty()
                    && ra.noise.is_empty();
                if both_int {
                    let bias = self.combine_bias(la.val, ra.val);
                    let v = self.emit_val(
                        ValueType::Int,
                        bias,
                        Op::BinaryInt(BinaryIntOp::Mul, la.val, ra.val),
                        span,
                        None,
                    );
                    return Ok(AffineVal::pure(v));
                }

                let lr = self.ensure_real(la.val, span)?;
                let rr = self.ensure_real(ra.val, span)?;

                // Conservative charge check: multiplying `ddt(x)` by a bias-dependent factor
                // `g(V)` is non-conservative and must be rejected!
                let ddt = if let Some(lq) = la.ddt {
                    if self.val_is_bias_dep(rr) {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Semantic,
                            span,
                            "non-conservative `g(V) * ddt(x)`: `ddt(...)` may only be scaled by bias-independent expressions (rewrite as `ddt(Q(V))`)",
                        ));
                    }
                    let bias = self.combine_bias(lq, rr);
                    Some(self.emit_val(
                        ValueType::Real,
                        bias,
                        Op::BinaryReal(BinaryRealOp::Mul, lq, rr),
                        span,
                        None,
                    ))
                } else if let Some(rq) = ra.ddt {
                    if self.val_is_bias_dep(lr) {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Semantic,
                            span,
                            "non-conservative `g(V) * ddt(x)`: `ddt(...)` may only be scaled by bias-independent expressions (rewrite as `ddt(Q(V))`)",
                        ));
                    }
                    let bias = self.combine_bias(lr, rq);
                    Some(self.emit_val(
                        ValueType::Real,
                        bias,
                        Op::BinaryReal(BinaryRealOp::Mul, lr, rq),
                        span,
                        None,
                    ))
                } else {
                    None
                };

                let s = if (self.is_const_zero(lr) && (la.ddt.is_some() || !la.noise.is_empty()))
                    || (self.is_const_zero(rr) && (ra.ddt.is_some() || !ra.noise.is_empty()))
                {
                    if self.is_const_zero(lr) { lr } else { rr }
                } else {
                    let bias = self.combine_bias(lr, rr);
                    let dep = self.combine_branch_dep(lr, rr);
                    self.emit_val(
                        ValueType::Real,
                        bias,
                        Op::BinaryReal(BinaryRealOp::Mul, lr, rr),
                        span,
                        dep,
                    )
                };

                let mut noise = Vec::with_capacity(la.noise.len() + ra.noise.len());
                for n in la.noise {
                    noise.push(self.scale_noise(n, rr, false, span));
                }
                for n in ra.noise {
                    noise.push(self.scale_noise(n, lr, false, span));
                }
                Ok(AffineVal { val: s, ddt, noise })
            }
            BinaryOp::Div => {
                if ra.ddt.is_some() || !ra.noise.is_empty() {
                    return Err(Diagnostic::new(
                        DiagnosticKind::Semantic,
                        span,
                        "illegal `ddt(...)` or noise operator in denominator",
                    ));
                }
                let both_int = self.val_type(la.val) == ValueType::Int
                    && self.val_type(ra.val) == ValueType::Int
                    && la.ddt.is_none()
                    && la.noise.is_empty();
                if both_int {
                    let bias = self.combine_bias(la.val, ra.val);
                    let v = self.emit_val(
                        ValueType::Int,
                        bias,
                        Op::BinaryInt(BinaryIntOp::Div, la.val, ra.val),
                        span,
                        None,
                    );
                    return Ok(AffineVal::pure(v));
                }
                let lr = self.ensure_real(la.val, span)?;
                let rr = self.ensure_real(ra.val, span)?;
                let ddt = if let Some(lq) = la.ddt {
                    if self.val_is_bias_dep(rr) {
                        return Err(Diagnostic::new(
                            DiagnosticKind::Semantic,
                            span,
                            "non-conservative `ddt(x) / g(V)`: `ddt(...)` may only be divided by bias-independent expressions",
                        ));
                    }
                    let bias = self.combine_bias(lq, rr);
                    Some(self.emit_val(
                        ValueType::Real,
                        bias,
                        Op::BinaryReal(BinaryRealOp::Div, lq, rr),
                        span,
                        None,
                    ))
                } else {
                    None
                };
                let s = if self.is_const_zero(lr) && (la.ddt.is_some() || !la.noise.is_empty()) {
                    lr
                } else {
                    let bias = self.combine_bias(lr, rr);
                    let dep = self.combine_branch_dep(lr, rr);
                    self.emit_val(
                        ValueType::Real,
                        bias,
                        Op::BinaryReal(BinaryRealOp::Div, lr, rr),
                        span,
                        dep,
                    )
                };
                let noise = la
                    .noise
                    .into_iter()
                    .map(|n| self.scale_noise(n, rr, true, span))
                    .collect();
                Ok(AffineVal { val: s, ddt, noise })
            }
            BinaryOp::Pow => {
                self.reject_ddt_or_noise(&la, span, "`pow`/`**`")?;
                self.reject_ddt_or_noise(&ra, span, "`pow`/`**`")?;
                let lr = self.ensure_real(la.val, span)?;
                let rr = self.ensure_real(ra.val, span)?;
                let bias = self.combine_bias(lr, rr);
                let v = self.emit_val(
                    ValueType::Real,
                    bias,
                    Op::BinaryReal(BinaryRealOp::Pow, lr, rr),
                    span,
                    None,
                );
                Ok(AffineVal::pure(v))
            }
            BinaryOp::Rem
            | BinaryOp::BitAnd
            | BinaryOp::BitOr
            | BinaryOp::BitXor
            | BinaryOp::Shl
            | BinaryOp::Shr => {
                self.reject_ddt_or_noise(&la, span, "integer operator")?;
                self.reject_ddt_or_noise(&ra, span, "integer operator")?;
                let li = self.ensure_int(la.val, span)?;
                let ri = self.ensure_int(ra.val, span)?;
                let iop = match op {
                    BinaryOp::Rem => BinaryIntOp::Rem,
                    BinaryOp::BitAnd => BinaryIntOp::BitAnd,
                    BinaryOp::BitOr => BinaryIntOp::BitOr,
                    BinaryOp::BitXor => BinaryIntOp::BitXor,
                    BinaryOp::Shl => BinaryIntOp::Shl,
                    BinaryOp::Shr => BinaryIntOp::Shr,
                    _ => unreachable!(),
                };
                let bias = self.combine_bias(li, ri);
                let v = self.emit_val(ValueType::Int, bias, Op::BinaryInt(iop, li, ri), span, None);
                Ok(AffineVal::pure(v))
            }
            BinaryOp::Eq
            | BinaryOp::Ne
            | BinaryOp::Lt
            | BinaryOp::Le
            | BinaryOp::Gt
            | BinaryOp::Ge => {
                self.reject_ddt_or_noise(&la, span, "comparison operator")?;
                self.reject_ddt_or_noise(&ra, span, "comparison operator")?;
                let cop = match op {
                    BinaryOp::Eq => CmpOp::Eq,
                    BinaryOp::Ne => CmpOp::Ne,
                    BinaryOp::Lt => CmpOp::Lt,
                    BinaryOp::Le => CmpOp::Le,
                    BinaryOp::Gt => CmpOp::Gt,
                    BinaryOp::Ge => CmpOp::Ge,
                    _ => unreachable!(),
                };
                let v = self.emit_cmp(cop, la.val, ra.val, span)?;
                Ok(AffineVal::pure(v))
            }
            BinaryOp::And | BinaryOp::Or => unreachable!("handled via short-circuit lowering"),
        }
    }

    fn scale_noise(
        &mut self,
        n: PendingNoise,
        gain: ValueId,
        divide: bool,
        span: Span,
    ) -> PendingNoise {
        let mut scale = |psd| {
            self.emit_val(
                ValueType::Real,
                BiasClass::Bias,
                Op::ScaleNoise { psd, gain, divide },
                span,
                None,
            )
        };
        let kind = match n.kind {
            PendingNoiseKind::White { psd } => PendingNoiseKind::White { psd: scale(psd) },
            PendingNoiseKind::Flicker { psd_1hz, exp } => PendingNoiseKind::Flicker {
                psd_1hz: scale(psd_1hz),
                exp,
            },
        };
        PendingNoise { kind, ..n }
    }

    pub(super) fn emit_cmp(
        &mut self,
        op: CmpOp,
        lhs: ValueId,
        rhs: ValueId,
        span: Span,
    ) -> Result<ValueId> {
        let both_int = self.val_type(lhs) == ValueType::Int && self.val_type(rhs) == ValueType::Int;
        if both_int {
            let bias = self.combine_bias(lhs, rhs);
            Ok(self.emit_val(ValueType::Bool, bias, Op::CmpInt(op, lhs, rhs), span, None))
        } else {
            let lr = self.ensure_real(lhs, span)?;
            let rr = self.ensure_real(rhs, span)?;
            let bias = self.combine_bias(lr, rr);
            Ok(self.emit_val(ValueType::Bool, bias, Op::CmpReal(op, lr, rr), span, None))
        }
    }

    pub(super) fn reject_ddt_or_noise(
        &self,
        av: &AffineVal,
        span: Span,
        context: &str,
    ) -> Result<()> {
        if av.ddt.is_some() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!("`ddt(...)` cannot be passed to {context}"),
            ));
        }
        if !av.noise.is_empty() {
            return Err(Diagnostic::new(
                DiagnosticKind::Semantic,
                span,
                format!("noise operator cannot be passed to {context}"),
            ));
        }
        Ok(())
    }
}
