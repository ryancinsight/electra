//! Iterative elaboration. Sibling instances reuse node and parameter scratch space.
use super::{
    parameters::ParamInit,
    source::{Deck, Loc},
    template::{Operation, Template},
};
use crate::{
    Circuit, FileError,
    netlist::{builder::Builder, value::DimValue},
};

struct Frame {
    model: usize,
    next: usize,
    node_base: usize,
    param_base: usize,
    parent_path_len: usize,
}

struct Expansion<'a> {
    builder: Builder,
    stack: Vec<Frame>,
    slots: Vec<usize>,
    params: Vec<DimValue>,
    path: String,
    models: &'a [Template<'a>],
}

impl<'a> Expansion<'a> {
    fn push(
        &mut self,
        model: usize,
        parent_path_len: usize,
        parent_params_range: std::ops::Range<usize>,
        overrides: &[(usize, super::parameters::Operand)],
        at: Loc,
        deck: &Deck,
    ) -> Result<(), FileError> {
        let node_base = self.slots.len();
        let param_base = self.params.len();
        let template = &self.models[model];
        self.slots
            .resize(node_base + template.nodes.len(), usize::MAX);
        self.slots[node_base] = 0;
        let param_count = template.param_dims.len();
        self.params.extend(
            template
                .param_dims
                .iter()
                .map(|&dim| DimValue { value: 0.0, dim }),
        );
        let mut overridden = vec![false; param_count];
        for (slot, operand) in overrides {
            let val = operand
                .eval_dim(&self.params[parent_params_range.clone()])
                .map_err(|msg| deck.error(at, msg))?;
            self.params[param_base + *slot] = val;
            overridden[*slot] = true;
        }
        for &slot in &template.eval_order {
            if overridden[slot] {
                continue;
            }
            let val = match &template.param_inits[slot] {
                ParamInit::Const(v) => *v,
                ParamInit::Expr(expr) => expr
                    .eval(&self.params[param_base..param_base + param_count])
                    .map_err(|msg| deck.error(at, msg))?,
            };
            self.params[param_base + slot] = val;
        }
        self.stack.push(Frame {
            model,
            next: 0,
            node_base,
            param_base,
            parent_path_len,
        });
        Ok(())
    }

    fn node(&mut self, node: usize, base: usize, label: &str) -> usize {
        let slot = &mut self.slots[base + node];
        if *slot == usize::MAX {
            *slot = self.builder.node(&self.path, label);
        }
        *slot
    }

    fn run(&mut self, deck: &Deck) -> Result<(), FileError> {
        self.push(0, 0, 0..0, &[], Loc { file: 0, line: 1 }, deck)?;
        while let Some(frame) = self.stack.last_mut() {
            let model = &self.models[frame.model];
            let Some(card) = model.cards.get(frame.next) else {
                self.slots.truncate(frame.node_base);
                self.params.truncate(frame.param_base);
                self.path.truncate(frame.parent_path_len);
                self.stack.pop();
                continue;
            };
            frame.next += 1;
            let (base, params) = (frame.node_base, frame.param_base);
            match &card.op {
                Operation::Device {
                    nodes: [a, b],
                    unit,
                    value,
                    input,
                    waveform,
                } => {
                    let a = self.node(*a, base, model.nodes[*a]);
                    let b = self.node(*b, base, model.nodes[*b]);
                    use crate::netlist::device::Input;
                    let input = match *input {
                        Input::Independent => Input::Independent,
                        Input::Potential(pair) => {
                            Input::Potential(pair.map(|n| self.node(n, base, model.nodes[n])))
                        }
                        Input::Branch(s) => Input::Branch(s),
                    };
                    let val = value
                        .eval_value(*unit, &self.params[params..])
                        .map_err(|msg| deck.error(card.at, msg))?;
                    self.builder
                        .emit([&self.path, card.name], a, b, input, val, waveform.clone())
                        .map_err(|msg| deck.error(card.at, msg))?;
                }
                Operation::Coupling { inductors, factor } => {
                    use crate::netlist::value::Unit;
                    factor
                        .eval_value(Unit::Gain, &self.params[params..])
                        .and_then(|value| {
                            self.builder
                                .couple([&self.path, card.name], inductors, value)
                        })
                        .map_err(|msg| deck.error(card.at, msg))?;
                }
                Operation::Instance {
                    target,
                    pins,
                    overrides,
                } => {
                    if self.models[*target]
                        .size
                        .is_some_and(|size| size.parts == 0)
                    {
                        continue;
                    }
                    let parent_len = self.path.len();
                    let child_slots = self.slots.len();
                    let child_params = self.params.len();
                    self.push(
                        *target,
                        parent_len,
                        params..child_params,
                        &model.overrides[overrides.clone()],
                        card.at,
                        deck,
                    )?;
                    for (pin, &local) in model.pins[pins.clone()].iter().enumerate() {
                        if self.models[*target].used_pins[pin] {
                            let id = self.node(local, base, model.nodes[local]);
                            self.slots[child_slots + pin + 1] = id;
                        }
                    }
                    self.path.push_str(card.name);
                    self.path.push('/');
                }
            }
        }
        Ok(())
    }
}

fn origin(models: &[Template], qualified: &str) -> Loc {
    let mut model = &models[0];
    for name in qualified.split('/') {
        let card = model
            .cards
            .iter()
            .find(|c| c.name == name)
            .expect("qualified path came from compiled cards");
        match card.op {
            Operation::Instance { target, .. } => model = &models[target],
            Operation::Device { .. } | Operation::Coupling { .. } => return card.at,
        }
    }
    unreachable!("qualified path ends at a primitive")
}

pub(super) fn build(
    models: &[Template],
    deck: &Deck,
    transient: bool,
) -> Result<Circuit, FileError> {
    let mut expansion = Expansion {
        builder: Builder::new(),
        stack: Vec::new(),
        slots: Vec::new(),
        params: Vec::new(),
        path: String::new(),
        models,
    };
    let size = models[0]
        .size
        .expect("root physical size checked during linking");
    expansion
        .builder
        .reserve(size.parts, size.resistors)
        .map_err(|error| {
            deck.error(
                Loc { file: 0, line: 1 },
                format!(
                    "cannot reserve storage for {} expanded parts: {error}",
                    size.parts
                ),
            )
        })?;
    expansion.run(deck)?;
    expansion.builder.finish(
        transient,
        || deck.error(Loc { file: 0, line: 1 }, "empty circuit"),
        |name, reason| deck.error(origin(models, name), format!("{name}: {reason}")),
    )
}
