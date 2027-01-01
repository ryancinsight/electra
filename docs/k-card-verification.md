# Coupled windings in nonlinear SPICE decks

Use `K1 Lp Ls 0.98` with positive linear self-inductances. The first node of
each winding is dotted. The factor is dimensionless. A positive coefficient
and a reversed secondary give the same polarity as a negative coefficient.
For portable ngspice decks, use one positive K card per pair and reverse the
leads as needed. Signed coefficients and a single card listing three or more
windings are Electra extensions. A K card does not model core saturation.

The parser resolves forward references in the instance that owns the card.
A parameter such as `{sense / 1V}` must give a dimensionless result. A bare
numeric API override has no unit metadata. Scripted `alter K1` and
`alterparam` preserve units from named parameters and expressions. Use labelled values in the deck when
the dimension must be checked. Scalar SPICE expression handling for other
device classes is unchanged.

The normalized inductance matrix has ones on its diagonal and k on each
paired entry. For a single card coupling n windings equally, its eigenvalues
are 1 − k (multiplicity n − 1) and 1 + (n − 1)k. This check avoids constructing
a dense matrix. Independent pairs retain the same two-winding calculation in a larger deck.
Their inverse uses a fused evaluation of 1 − k² to resolve small leakage.
Overlapping cards still require a full passivity test.
A negative eigenvalue makes the deck nonpassive. A zero
eigenvalue can describe an ideal transformer for AC, linear transient and
pole-zero calculations. Nonlinear time stepping needs a well-conditioned,
positive definite matrix to recover currents from flux. The switched API
also needs leakage. Neither path silently perturbs a singular model.

## Numerical checks

For two windings with series resistances R1 and R2, M = k sqrt(L1 L2).
The voltage across R2 divided by source voltage is

```text
s M R2 / [(R1 + s L1)(R2 + s L2) - s² M²].
```

The two finite poles for 20 and 40 ohms, 2 and 8 µH, k = 0.5 are
−1.57735026919e7 and −4.22649730810e6 per second. There is one zero at
the origin. In ngspice remove the independent input voltage source before
running `pz a 0 c 0 vol pz` so that it does not short the test port.

The example decks in [examples/nonlinear](../examples/nonlinear/) use
synthetic component values for numerical testing. They are not validated
transducer models or hardware drive recommendations.

| Deck | Reference columns in SI units | Purpose |
| --- | --- | --- |
| kpulse.cir | t, V(c), I(L1), I(L2) | Original 200 ns pulse reproduction |
| match180.cir | f, Re V(out), Im V(out), Re I(V1), Im I(V1) | 180 kHz nominal, 50 Ω source into a 1:2 transformer and a one-mode Butterworth–Van Dyke load |
| match220.cir | t, V(left), V(right), I(V1), I(V2) | Two instances of a 220 kHz transformer and motional branch, with different coupling and a clamp on the left output |
| match1meg.cir | t, V(out), I(V1) | 1 MHz sinusoid, 12.5 Ω source, 1:2 transformer, one-mode load and antiparallel diode clamps |

The nominal impedance transformation reflects the motional resistance
divided by four at series resonance. Static capacitance, magnetizing current,
leakage and clamps affect the actual input. The AC test eliminates the load
analytically and compares both complex quantities. The transient tests check
each time and value without fitting an offset, phase, amplitude or polarity.
The switched comparison starts at specified currents and uses the switched
phase propagator at each nonlinear output time.

The two 220 kHz channels share only ground. Each has a 50 Ω source, a
150 µH to 600 µH transformer and a 1.2 nF shunt across a series motional
branch of 200 Ω, 4.361276844 mH and 120 pF. The left channel uses the
default k of 0.975 and a 1 V peak input. The right overrides k to 0.95
and uses 0.3 V peak. The transient comparison includes both signed source
currents and both load voltages over 10 µs. This checks startup and
instance isolation, without assuming steady state.

Run from the workspace root. The tests use the checked-in tables and do not
require a simulator. Regeneration needs Python 3 and ngspice 44.2. Review
roundoff and simulator changes before replacing any reference.

```sh
cargo test --release --locked -p electra-circuit --test k_contract --test k_ngspice --test coupled_inductors
python3 scripts/k-reference.py /tmp/electra-k
for name in kpulse match180 match220 match1meg; do
  diff -u "examples/nonlinear/$name.dat" "/tmp/electra-k/$name.dat"
done
```

[ngspice manual, coupled inductors](https://ngspice.sourceforge.io/docs/ngspice-46-manual.pdf#page=87)
