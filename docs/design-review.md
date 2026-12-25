# Design review

`electra-review` reads a KiCad schematic and looks for patterns that cost parts, margin or function. Each finding names the parts, the facts behind it, where each fact comes from, what to do instead, and when the present design is right.

```sh
cargo run --release --locked -p electra-review --bin electra-review -- board.kicad_sch
cargo run --release --locked -p electra-review --bin electra-review -- board.kicad_sch --with board.txt --format sarif --deny error
cargo run --release --locked -p electra-review --bin electra-review -- --list
```

The exit code is 1 if a finding has the level of `--deny` or a higher one, and 2 if the input cannot be read. `--rule ID` limits the review to some rules. `--format` gives text, JSON with every value in its SI unit, or SARIF 2.1.0 with parts and nets as logical locations. The library entry points are `Design::new`, `review` and `review_with`.

## Rules

| Rule | Aim | Finds | Decided by |
| --- | --- | --- | --- |
| `capacitor-voltage` | stress | Steady voltage above the rating or the chosen share of it | Voltage between the nets over the rated voltage |
| `resistor-load` | stress | Steady power or voltage above the rating or the chosen share of it | V²/R and V over the ratings |
| `capacitor-bias` | stress | Class 2 ceramic of 1 µF or more at half its rated voltage or more | Asks for the curve of the maker |
| `i2c-pull-up` | robustness | Pull-up missing, doubled, too strong or too weak | (V − V_OL)/I_OL and t_r/(C ln(7/3)) of UM10204 |
| `no-decoupling` | robustness | Supply pin of a circuit on a net without a capacitor | Connections, also through links up to 1 Ω |
| `coil-without-clamp` | robustness | Transistor that switches a coil without a diode, suppressor or snubber | Connections |
| `floating-gate` | robustness | Gate that only a connector or a processor port drives | Connections, also through a series resistor |
| `same-value-lines` | consolidation | One value on several order lines where one of the parts covers all | Each stated rating of the kept part is at least as good |
| `near-values` | consolidation | Pull resistors and bypass capacitors with needless variety | Exact smallest set of the present values |
| `redundant-parts` | consolidation | Two parts in series or parallel that one standard part replaces | Difference within the tolerance, and no new order line |
| `odd-value` | consolidation | Value outside the preferred numbers of IEC 60063 | Nearest member of E96 or E24 |

A finding is `found` if stated facts decide it, `review` if it rests on an assumption that it names, and `open` if a fact is missing that would decide it. A rule stays silent if it knows too little even for an assumption.

## What is read

- **Values:** `4k7`, `4,7K`, `10kR`, `R005`, `0.1uF 100V`, `22uF/25V` and long names such as `CC1206_10UF_25V_10%_X7R`. `M` is a million. A capacitor without a unit has no known value.
- **Ratings:** the fields `Tolerance`, `Voltage`, `Power`, `Dielectric` and `Case`, the value text, the footprint, and the part numbers of ceramic capacitors of Murata, TDK, Kemet, Samsung and Yageo. A resistor without a stated power takes what is usual for its size, and the finding says so.
- **Supplies:** names such as `+3V3`, `P12V`, `VDD_1V8` and `VCC` make a net a supply. `3V3_EN` is a signal. `P3V3_CLK` is a supply if a supply pin of a circuit is on it.
- **Parts that are not fitted:** `DNP`, `DNF`, `NA(...)` and the like in the value, or a field `Mounted` with `No`.

## Operating conditions

A schematic does not state currents, supply ranges or the capacitance of a bus. A text file does, with one statement per line.

```text
profile nasa                                 # industrial (default), nasa or ecss
net VBUS voltage 4.5..5.5V
net SDA capacitance 120pF clock 400kHz
accept redundant-parts R1 R2: the pair shares the power
```

| Limit | industrial | nasa | ecss |
| --- | --- | --- | --- |
| Ceramic and film capacitor, share of the rated voltage | 0.8 | 0.6 | none |
| Solid tantalum | 0.5 | 0.5 up to 70 °C | none |
| Aluminium electrolytic | 0.9 | none | none |
| Film chip resistor, share of the power | 0.8 | 0.6 up to 70 °C | 0.5 up to 85 °C |
| Film chip resistor, share of the working voltage | 1 | 0.8 | 0.8 |

The industrial limits are those of Electra and no standard. The others are from [NASA EEE-INST-002 with addendum 1](https://nepp.nasa.gov/docuploads/FFB52B88-36AE-4378-A05B2C084B5EE2CC/EEE-INST-002_add1.pdf) and table 6-30 of [ECSS-Q-ST-30-11C Rev. 2](https://ecss.nl/wp-content/uploads/2022/07/ECSS-Q-ST-30-11C-Rev.2(23June2021).pdf). The capacitor limits of ECSS are not in the text that could be read, so that profile only reports voltages above the rating.

Accept a finding in the conditions as above, or in the schematic with a field `Electra.Accept` that holds `rule: reason` on every part of the finding. A reason is required. The report lists accepted findings, and SARIF marks them as suppressed. A field `Electra.Range` such as `9k..11k` states how far the value of a part can move, and goes before the factor of two that `near-values` assumes for a pull resistor or bypass capacitor.

## Measured on open designs

The rules ran on 60 schematics with 6,959 parts: the demo projects of KiCad 9 and 13 open hardware projects of Antmicro, Olimex, Opulo, Great Scott Gadgets and others, read with the schematic reader of [#244](https://github.com/ryancinsight/electra/pull/244). Files older than KiCad 9 had their version number changed for this. They gave 61 findings. The author of the rules read each of them. That is no judgment by the designers, and there is no count of what the rules miss in these designs.

| Rule | Findings | Right | Doubtful |
| --- | --- | --- | --- |
| `capacitor-bias` | 21 | 21 questions | |
| `i2c-pull-up` | 3 | 3 | |
| `no-decoupling` | 4 | 3 | 1, a module drawn as a circuit |
| `floating-gate` | 2 | 2 | |
| `same-value-lines` | 19 | 19 | |
| `near-values` | 2 | 1 | 1, a 1.3 kΩ resistor whose job is not drawn |
| `redundant-parts` | 4 | 3 | 1, a pair that can be there to trim |
| `odd-value` | 6 | 6 | |

`capacitor-voltage`, `resistor-load` and `coil-without-clamp` found nothing in them and are only covered by the tests. The largest design has 1,507 parts and takes 0.25 s, most of it to read 40 MB of files.

The first version of `redundant-parts` gave 50 false findings on one board, because pairs of equal resistors share heat and capacitors on a supply have their own places. Such pairs are now left out unless the load is known. A new rule should run on real designs before it is on by default.
