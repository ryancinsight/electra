use super::*;

impl Lowerer<'_> {
    fn bank_slot(ty: ValueType) -> usize {
        match ty {
            ValueType::Real => 0,
            ValueType::Int => 1,
            ValueType::Bool => 2,
        }
    }

    pub(super) fn val_meta(&self, id: ValueId) -> ValueMeta {
        self.values[id.0 as usize]
    }

    pub(super) fn val_type(&self, id: ValueId) -> ValueType {
        self.values[id.0 as usize].ty
    }

    pub(super) fn val_bias(&self, id: ValueId) -> BiasClass {
        self.values[id.0 as usize].bias
    }

    pub(super) fn alloc_local(&mut self, name: impl Into<String>, ty: ValueType) -> LocalId {
        let bank = Self::bank_slot(ty);
        let bank_index = self.local_bank_counts[bank] as u32;
        self.local_bank_counts[bank] += 1;
        let id = LocalId(self.locals.len() as u32);
        self.locals.push(LocalMeta {
            name: name.into(),
            ty,
            bank_index,
        });
        id
    }

    pub(super) fn val_is_bias_dep(&self, id: ValueId) -> bool {
        self.val_bias_dep[id.0 as usize]
    }

    fn op_is_bias_dep(&self, op: &Op) -> bool {
        match op {
            Op::ConstReal(_)
            | Op::ConstInt(_)
            | Op::ConstBool(_)
            | Op::ParamReal(_)
            | Op::ParamInt(_)
            | Op::ParamGiven(_)
            | Op::Temperature
            | Op::Vt
            | Op::Mfactor => false,
            Op::NodeDiff { .. }
            | Op::BranchFlow(_)
            | Op::Abstime
            | Op::IsNoiseEval
            | Op::Analysis(_) => true,
            Op::VtAt(a)
            | Op::IntToReal(a)
            | Op::RealToInt(a)
            | Op::ToBool(a)
            | Op::BoolToInt(a)
            | Op::BoolToReal(a)
            | Op::UnaryReal(_, a)
            | Op::UnaryInt(_, a)
            | Op::BoolNot(a) => self.val_is_bias_dep(*a),
            Op::BinaryReal(_, a, b)
            | Op::BinaryInt(_, a, b)
            | Op::CmpReal(_, a, b)
            | Op::CmpInt(_, a, b) => self.val_is_bias_dep(*a) || self.val_is_bias_dep(*b),
            Op::LoadLocal(_) => true,
            _ => false,
        }
    }

    pub(super) fn emit_val(
        &mut self,
        ty: ValueType,
        bias: BiasClass,
        op: Op,
        span: Span,
        branch_dep: Option<[usize; 2]>,
    ) -> ValueId {
        let dep = self.op_is_bias_dep(&op);
        self.emit_val_with_dep(ty, bias, dep, op, span, branch_dep)
    }

    pub(super) fn emit_val_with_dep(
        &mut self,
        ty: ValueType,
        placement_bias: BiasClass,
        semantically_bias_dep: bool,
        op: Op,
        span: Span,
        branch_dep: Option<[usize; 2]>,
    ) -> ValueId {
        // Only hoist into `init_insts` at top-level unconditional control flow (`cf_depth == 0`).
        let effective_bias = if self.cf_depth == 0 && placement_bias == BiasClass::Init {
            BiasClass::Init
        } else {
            BiasClass::Bias
        };
        let bank = Self::bank_slot(ty);
        let bank_index = match effective_bias {
            BiasClass::Init => {
                let idx = self.init_bank_counts[bank] as u32;
                self.init_bank_counts[bank] += 1;
                idx
            }
            BiasClass::Bias => {
                let idx = self.eval_bank_counts[bank] as u32;
                self.eval_bank_counts[bank] += 1;
                idx
            }
        };
        let id = ValueId(self.values.len() as u32);
        self.values.push(ValueMeta {
            ty,
            bias: effective_bias,
            bank_index,
        });
        self.single_branch_dep.push(branch_dep);
        self.val_bias_dep.push(semantically_bias_dep);
        let inst = Inst {
            dst: Some(id),
            op,
            span,
        };
        match effective_bias {
            BiasClass::Init => self.init_insts.push(inst),
            BiasClass::Bias => self.eval_insts.push(inst),
        }
        id
    }

    pub(super) fn emit_effect(&mut self, to_init: bool, op: Op, span: Span) -> usize {
        let inst = Inst {
            dst: None,
            op,
            span,
        };
        if to_init && self.cf_depth == 0 {
            let idx = self.init_insts.len();
            self.init_insts.push(inst);
            idx
        } else {
            let idx = self.eval_insts.len();
            self.eval_insts.push(inst);
            idx
        }
    }

    pub(super) fn const_real(&mut self, v: f64, span: Span) -> ValueId {
        self.emit_val(
            ValueType::Real,
            BiasClass::Init,
            Op::ConstReal(v),
            span,
            None,
        )
    }

    pub(super) fn const_int(&mut self, v: i64, span: Span) -> ValueId {
        self.emit_val(ValueType::Int, BiasClass::Init, Op::ConstInt(v), span, None)
    }

    pub(super) fn const_bool(&mut self, v: bool, span: Span) -> ValueId {
        self.emit_val(
            ValueType::Bool,
            BiasClass::Init,
            Op::ConstBool(v),
            span,
            None,
        )
    }

    pub(super) fn ensure_real(&mut self, v: ValueId, span: Span) -> Result<ValueId> {
        let meta = self.val_meta(v);
        let dep = self.val_is_bias_dep(v);
        match meta.ty {
            ValueType::Real => Ok(v),
            ValueType::Int => Ok(self.emit_val_with_dep(
                ValueType::Real,
                meta.bias,
                dep,
                Op::IntToReal(v),
                span,
                None,
            )),
            ValueType::Bool => Ok(self.emit_val_with_dep(
                ValueType::Real,
                meta.bias,
                dep,
                Op::BoolToReal(v),
                span,
                None,
            )),
        }
    }

    pub(super) fn ensure_int(&mut self, v: ValueId, span: Span) -> Result<ValueId> {
        let meta = self.val_meta(v);
        match meta.ty {
            ValueType::Int => Ok(v),
            ValueType::Real => {
                Ok(self.emit_val(ValueType::Int, meta.bias, Op::RealToInt(v), span, None))
            }
            ValueType::Bool => {
                Ok(self.emit_val(ValueType::Int, meta.bias, Op::BoolToInt(v), span, None))
            }
        }
    }

    pub(super) fn ensure_bool(&mut self, v: ValueId, span: Span) -> Result<ValueId> {
        let meta = self.val_meta(v);
        match meta.ty {
            ValueType::Bool => Ok(v),
            ValueType::Real | ValueType::Int => {
                Ok(self.emit_val(ValueType::Bool, meta.bias, Op::ToBool(v), span, None))
            }
        }
    }

    pub(super) fn combine_bias(&self, a: ValueId, b: ValueId) -> BiasClass {
        if self.val_bias(a) == BiasClass::Init && self.val_bias(b) == BiasClass::Init {
            BiasClass::Init
        } else {
            BiasClass::Bias
        }
    }

    pub(super) fn combine_branch_dep(&self, a: ValueId, b: ValueId) -> Option<[usize; 2]> {
        let da = self.single_branch_dep[a.0 as usize];
        let db = self.single_branch_dep[b.0 as usize];
        match (da, db) {
            (Some(p), None) | (None, Some(p)) => Some(p),
            (Some(p1), Some(p2)) if p1 == p2 => Some(p1),
            _ => None,
        }
    }

    pub(super) fn add_path(&mut self, pair: [usize; 2]) {
        if pair[0] == pair[1] {
            return;
        }
        let canon = canonical_pair(pair);
        if self.path_set.insert(canon) {
            self.paths.push(pair);
        }
    }

    pub(super) fn add_junction(&mut self, pair: [usize; 2]) {
        if pair[0] == pair[1] {
            return;
        }
        let canon = canonical_pair(pair);
        if self.junction_set.insert(canon) {
            self.junctions.push(pair);
        }
    }
}
