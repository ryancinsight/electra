//! Preserve dimensions for K factors through nested parameter scopes.
use super::Params;
use crate::netlist::{
    device, split_brace_fields_into,
    value::{Dim, DimExpr, DimValue, Unit, strip_outer_braces},
};
use std::collections::HashMap;

pub(in crate::netlist) type Dimensions = HashMap<String, Result<DimValue, String>>;

impl Params<'_> {
    pub(in crate::netlist) fn child_dimensions(&self) -> Option<Dimensions> {
        self.dimensions.as_ref().map(|_| Dimensions::new())
    }

    fn has_binding(&self, name: &str) -> bool {
        self.values.contains_key(name) || self.outer.is_some_and(|p| p.has_binding(name))
    }

    fn binding(&self, name: &str) -> Result<DimValue, String> {
        let mut scope = Some(self);
        while let Some(params) = scope {
            if let Some(value) = params.dimensions.as_ref().and_then(|m| m.get(name)) {
                return value.clone();
            }
            // The public numeric override interface supplies unlabelled base values.
            if let Some(&value) = params.values.get(name) {
                return Ok(DimValue {
                    value,
                    dim: Dim::DIMENSIONLESS,
                });
            }
            scope = params.outer;
        }
        Err(format!("unknown parameter '{name}'"))
    }

    pub(in crate::netlist) fn quantity(&self, text: &str) -> Result<DimValue, String> {
        let mut env = Vec::new();
        // A deck may shadow pi or e. The compiler falls back to the built-in
        // constant on lookup failure, so retain any error from a real binding.
        let mut shadow_error = None;
        let expr = DimExpr::compile(text, |name| {
            let value = self.binding(name).inspect_err(|e| {
                if matches!(name, "pi" | "e") && self.has_binding(name) {
                    shadow_error = Some(e.clone());
                }
            })?;
            let index = env.len();
            env.push(value);
            Ok((index, value.dim))
        })?;
        if let Some(error) = shadow_error {
            return Err(error);
        }
        expr.eval(&env)
    }

    pub(in crate::netlist) fn coupling_card(&self, text: &str) -> Result<String, String> {
        if !text.contains('{') {
            return Ok(text.to_owned());
        }
        let mut fields = Vec::new();
        split_brace_fields_into(text, &mut fields)?;
        let (_, factor) = device::coupling(fields[0], &fields[1..])?;
        if strip_outer_braces(factor).is_none() {
            return Err("expected a braced coupling expression".into());
        }
        let checked = self.quantity(factor)?;
        checked.into_unit(Unit::Gain)?;
        let prefix = text
            .strip_suffix(factor)
            .expect("last field of trimmed card");
        Ok(format!("{prefix}{:e}", checked.value))
    }
}
