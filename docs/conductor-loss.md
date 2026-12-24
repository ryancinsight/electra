# Conductor and dielectric loss

`electra_ac::conductor` gives the impedance of round wires and tubes with skin effect and the loss of a round wire in the field of other conductors. `dielectric::DielectricLoss` gives a causal loss tangent. `interconnect::CoaxCable` and `pdn::DissipativeCapacitor` combine them into parts.

## Equations

The axial field in a straight conductor obeys `E'' + E'/r = (1 + j)² E / δ²` with the skin depth `δ = 1/√(π f μ σ)`. All quantities below are per unit length and use exp(+jωt).

| Quantity | Solution |
| --- | --- |
| Wire of radius a, internal impedance | `R₀ (x/2) I₀(x)/I₁(x)`, `x = (1 + j) a/δ`, `R₀ = 1/(π a² σ)` |
| Wire in a uniform transverse field H | `jωμ₀ 2πa² (H/I)² χ`, `χ = (μᵣ + 1 − x I₀/I₁)/(μᵣ − 1 + x I₀/I₁)` |
| Tube, return in the bore or outside | Ratio of the field to the enclosed current at the surface that faces the return |
| Dielectric | `ε(ω) = ε∞ + K ln((ω₂ + jω)/(ω₁ + jω))`, fixed by the loss tangent at one frequency |

The wire uses a continued fraction for the ratio of the two Bessel functions up to a radius of 20 skin depths and the ratio of their asymptotic series above. The ratio does not overflow. The tube integrates the diffusion equation in Taylor series from the far surface, or from 20 skin depths inside a thicker wall. The dielectric is the Djordjevic–Sarkar model. Its relaxations are all positive, so a part that uses it is passive and causal and can be fitted for time-domain work.

## Limits

- The conductors are straight, smooth and homogeneous. A braided shield has a higher resistance than the tube of the same size.
- The transverse field is uniform over the wire. Wires that nearly touch disturb it.
- The line carries the TEM mode only. Current along the line inside the conductors is the only longitudinal field.
- Conductivity, permeability and loss tangent are values at the operating point. `Metal::annealed_copper` gives copper at a temperature by the linear law of NBS Handbook 100. Its three constants are public, so other crates can use the same data.

## Verification

The tests hold wires, tubes and the complete line against mpmath with 40 to 50 digits: Bessel functions I and K for the conductors, the logarithm for the dielectric, and cosh and sinh for the line. A further 150 random tubes and wires with radii and walls from 1 µm to 1 cm, from 1 Hz to 100 GHz and up to 2,000 skin depths across, agreed within 5e−15 in each component of the internal and the transverse impedance. A tube with a vanishing bore gives the solid wire, which checks the two algorithms against each other. A sum of 4,000 Debye relaxations gives the dielectric.

A cable of the size of RG-58 with solid copper conductors and a loss tangent of 4e−4 attenuates by 0.45 dB at 100 kHz, 1.57 dB at 2 MHz and 11.6 dB at 100 MHz per 100 m. Its inductance falls from 290 nH/m at 1 kHz to 237 nH/m at 100 MHz, as the field leaves the conductors.

A sweep of 200,000 points from 1 kHz to 1 GHz takes about 0.3 µs per wire impedance and 0.8 µs per tube on Linux x86-64 with Rust 1.97. Nothing is allocated.

```sh
cargo test --locked -p electra-ac --test conductor --test dielectric --test cable
```
