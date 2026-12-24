# Uniform transmission-line qualification

The radial finite-volume solve holds ideal concentric conductors at fixed potentials. It conserves flux through each annular shell, accumulating the potential drop with midpoint face area. In a homogeneous dielectric the magnetic solution uses the same geometric integral. Both the extraction and frequency response need constant auxiliary storage.

The reference has radii 0.25 and 1 mm, relative permittivity 2.1, vacuum permittivity 8.8541878128 pF/m and permeability 4π × 10⁻⁷ H/m. Compare 8, 16 and 32 uniform shells to C′ = 2πε / ln(b/a) and L′ = μ ln(b/a) / 2π. The gate allows 2% absolute relative error and 1% change on the final refinement. This geometry qualifies axisymmetric external TEM fields with homogeneous fill and ideal conductors. Planar microstrip, dispersion and internal inductance require separate qualification.

A one-metre 250 nH / 100 pF lossless line has a 50 Ω characteristic impedance and 5 ns one-way transit. At 1–200 MHz in 1 MHz increments the tests de-embed matched/open/short loads, recover delay from the transmission phase slope and check the largest scattering singular value. A second line with 3 Ω series loss and 1 mS shunt loss has independent ABCD-to-S checks in both directions at 75 Ω reference impedance.

`Line::at` evaluates sinh(γ)/γ and cosh(γ) with the decaying factor exp(−γ) taken out, and forms the reflection from the series and shunt terms Z sinh(γ)/γ and Y sinh(γ)/γ. The earlier form 1 − ρ²exp(−2γ) cancelled for electrically short routes and for a characteristic impedance far from the reference: it lost up to ten of the sixteen digits of the reflection. Against 60-digit arithmetic on 4,000 random routes (R 0.1 mΩ–1 kΩ, L 0.1 nH–10 µH, G 1 pS–1 mS, C 0.1 pF–1 nF, 10 mHz–10 GHz, 50 Ω), both coefficients and the largest singular value are now within 9 units in the last place. This figure needs an Eunomia release with the corrected complex square root ([eunomia#377](https://github.com/ryancinsight/eunomia/pull/377)). With Eunomia 0.13.14 the attenuation of a route whose loss angle is below about 1e-8 is still lost.

Run `cargo test --locked -p electra-ac --test interconnect`.
