use super::*;
/// Adapter bridging any fixed-arity [`CompactModel<N>`] to [`CompactModelPlugin`] with an
/// explicit terminal permutation between caller pin order and the inner model's pin order.
///
/// For example, [`crate::semiconductor::Psp103`] uses internal `[D, G, B, S]` while SPICE caller pin order is
/// `[D, G, S, B]`, so wrapping it uses `inner_from_caller = [0, 1, 3, 2]`.
#[derive(Clone, Debug)]
pub struct CompactAdapter<M, const N: usize> {
    model: M,
    name: &'static str,
    /// `inner_from_caller[inner_idx] = caller_idx`.
    inner_from_caller: [usize; N],
    /// `caller_from_inner[caller_idx] = inner_idx`.
    caller_from_inner: [usize; N],
    leads: Vec<(usize, &'static str, ElectricalImpedance)>,
    paths: Vec<[usize; 2]>,
    junctions: Vec<[usize; 2]>,
    stores: Vec<[usize; 2]>,
}

impl<M: CompactModel<N>, const N: usize> CompactAdapter<M, N> {
    /// Wrap `model` using identity terminal order (`[0, 1, ..., N - 1]`).
    #[must_use]
    pub fn new(model: M, name: &'static str) -> Self {
        let id = std::array::from_fn(|i| i);
        Self::with_permutation(model, name, id).expect("identity is a valid permutation")
    }

    /// Wrap `model` with explicit permutation `inner_from_caller` where
    /// `inner_from_caller[inner_idx] = caller_idx`. Returns `None` if `inner_from_caller` is not
    /// a permutation of `0..N`.
    #[must_use]
    pub fn with_permutation(
        model: M,
        name: &'static str,
        inner_from_caller: [usize; N],
    ) -> Option<Self> {
        let mut seen = [false; N];
        let mut caller_from_inner = [0usize; N];
        for (inner, &caller) in inner_from_caller.iter().enumerate() {
            if caller >= N || seen[caller] {
                return None;
            }
            seen[caller] = true;
            caller_from_inner[caller] = inner;
        }
        let map_pairs = |pairs: &[[usize; 2]]| -> Vec<[usize; 2]> {
            pairs
                .iter()
                .map(|&[a, b]| [inner_from_caller[a], inner_from_caller[b]])
                .collect()
        };
        Some(Self {
            model,
            name,
            inner_from_caller,
            caller_from_inner,
            leads: Vec::new(),
            paths: map_pairs(M::PATHS),
            junctions: map_pairs(M::JUNCTIONS),
            stores: map_pairs(M::STORES),
        })
    }

    /// Attach constant isothermal series lead resistances in caller pin numbering.
    #[must_use]
    pub fn with_lead_resistances(
        mut self,
        leads: Vec<(usize, &'static str, ElectricalImpedance)>,
    ) -> Self {
        self.leads = leads;
        self
    }

    /// Borrow the wrapped inner model.
    #[must_use]
    pub fn inner(&self) -> &M {
        &self.model
    }

    #[inline]
    fn to_inner_volts(&self, volts: &[f64]) -> Option<[f64; N]> {
        if volts.len() != N || N == 0 {
            return None;
        }
        let v_ref = volts[self.inner_from_caller[N - 1]];
        Some(std::array::from_fn(|i| {
            volts[self.inner_from_caller[i]] - v_ref
        }))
    }
}

impl<M: CompactModel<N> + Send + Sync, const N: usize> CompactModelPlugin for CompactAdapter<M, N> {
    fn model_name(&self) -> &'static str {
        self.name
    }

    fn num_terminals(&self) -> usize {
        N
    }

    fn lead_resistances(&self) -> Vec<(usize, &'static str, ElectricalImpedance)> {
        self.leads.clone()
    }

    fn paths(&self) -> &[[usize; 2]] {
        &self.paths
    }

    fn junctions(&self) -> &[[usize; 2]] {
        &self.junctions
    }

    fn stores(&self) -> &[[usize; 2]] {
        &self.stores
    }

    fn load(&self, volts: &[f64]) -> Option<DynCompactLoad> {
        let mut out = DynCompactLoad::zeros(N);
        self.load_into(volts, &mut out)?;
        Some(out)
    }

    fn load_into(&self, volts: &[f64], out: &mut DynCompactLoad) -> Option<()> {
        let v_in = self.to_inner_volts(volts)?;
        let load = self.model.load(&v_in)?;
        out.reset(N);
        let ref_c = self.inner_from_caller[N - 1];
        for i in 0..N {
            let r = self.inner_from_caller[i];
            out.currents[r] = load.currents[i];
            for j in 0..N {
                let c = self.inner_from_caller[j];
                let g = load.jacobian[i][j];
                out.jacobian[r * N + c] += g;
                out.jacobian[r * N + ref_c] -= g;
            }
        }
        out.is_finite().then_some(())
    }

    fn stored(&self, volts: &[f64]) -> Option<DynCompactCharge> {
        let mut out = DynCompactCharge::zeros(N, self.stores.len());
        self.stored_into(volts, &mut out)?;
        Some(out)
    }

    fn stored_into(&self, volts: &[f64], out: &mut DynCompactCharge) -> Option<()> {
        let v_in = self.to_inner_volts(volts)?;
        let ch = self.model.stored(&v_in)?;
        let s = self.stores.len();
        out.reset(N, s);
        let ref_c = self.inner_from_caller[N - 1];
        for p in 0..s {
            out.charges[p] = ch.charges[p];
            out.grain[p] = ch.grain[p];
            for j in 0..N {
                let c = self.inner_from_caller[j];
                let g = ch.gradient[p][j];
                out.gradient[p * N + c] += g;
                out.gradient[p * N + ref_c] -= g;
            }
        }
        for i in 0..N {
            let r = self.inner_from_caller[i];
            for j in 0..N {
                let c = self.inner_from_caller[j];
                let cap = ch.capacitance[i][j];
                out.capacitance[r * N + c] += cap;
                out.capacitance[r * N + ref_c] -= cap;
            }
        }
        out.is_finite().then_some(())
    }

    fn start(&self) -> Vec<f64> {
        if N == 0 {
            return Vec::new();
        }
        let s_in = self.model.start();
        let ref_val = s_in[self.caller_from_inner[N - 1]];
        let mut out = vec![0.0; N];
        for i in 0..N {
            out[self.inner_from_caller[i]] = s_in[i] - ref_val;
        }
        out
    }

    fn limit(&self, new: &[f64], old: &[f64], out: &mut [f64]) {
        if N == 0 || new.len() != N || old.len() != N || out.len() != N {
            if out.len() == new.len() {
                out.copy_from_slice(new);
            }
            return;
        }
        let Some(new_in) = self.to_inner_volts(new) else {
            out.copy_from_slice(new);
            return;
        };
        let Some(old_in) = self.to_inner_volts(old) else {
            out.copy_from_slice(new);
            return;
        };
        let lim_in = self.model.limit(new_in, &old_in);
        if lim_in == new_in {
            out.copy_from_slice(new);
            return;
        }
        let ref_val = lim_in[self.caller_from_inner[N - 1]];
        for i in 0..N {
            out[self.inner_from_caller[i]] = lim_in[i] - ref_val;
        }
    }

    fn noise_sources(
        &self,
        volts: &[f64],
        temperature: ThermodynamicTemperature,
    ) -> Vec<PluginNoiseSource> {
        let Some(v_in) = self.to_inner_volts(volts) else {
            return Vec::new();
        };
        self.model
            .noise_sources(&v_in, temperature)
            .into_iter()
            .map(|ns| {
                PluginNoiseSource::white(
                    ns.label,
                    [
                        self.inner_from_caller[ns.terminals[0]],
                        self.inner_from_caller[ns.terminals[1]],
                    ],
                    ns.white_psd_a2_per_hz,
                    ns.flicker_current_a,
                )
            })
            .collect()
    }

    fn runaway_junction(&self, volts: &[f64]) -> bool {
        self.to_inner_volts(volts)
            .is_some_and(|v_in| self.model.runaway_junction(&v_in))
    }
}
