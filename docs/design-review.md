# Design review

`electra-review` reads a KiCad schematic and looks for patterns that cost parts, margin or function. Each finding names the parts, the facts behind it, where each fact comes from, what to do instead, and when the present design is right.

```sh
cargo run --release --locked -p electra-review --bin electra-review -- board.kicad_sch
cargo run --release --locked -p electra-review --bin electra-review -- board.kicad_sch --with board.txt --format sarif --deny error
cargo run --release --locked -p electra-review --bin electra-review -- --list
```

The exit code is 1 if a finding has the level of `--deny` or a higher one, and 2 if the input cannot be read. `--rule ID` limits the review to some rules. `--format` gives text, JSON with every value in its SI unit, or SARIF 2.1.0 with parts and nets as logical locations. All three name the nets and parts of the conditions that the schematic does not have. The library entry points are `Design::new`, `review` and `review_with`.

## Rules

| Rule | Aim | Finds | Decided by |
| --- | --- | --- | --- |
| `capacitor-voltage` | stress | Steady voltage above the rating or the chosen share of it | Voltage between the nets over the rated voltage |
| `resistor-load` | stress | Steady power or voltage above the rating or the chosen share of it | V²/R and V over the ratings |
| `capacitor-bias` | stress | Class 2 ceramic of 1 µF or more at half its rated voltage or more | Asks for the curve of the maker |
| `i2c-pull-up` | robustness | Pull-up missing, doubled, too strong, too weak or to two supplies, for clocks up to 1 MHz | (V − V_OL)/I_OL and t_r/(C ln(7/3)) of UM10204 |
| `no-decoupling` | robustness | Supply pin of a circuit on a net without a capacitor | Names and types of the pins, and connections, also through links up to 1 Ω |
| `coil-without-clamp` | robustness | Transistor that switches a coil without a diode, suppressor or snubber | Connections |
| `floating-gate` | robustness | Gate that only a connector or a processor port drives | Connections, also through a series resistor |
| `linear-regulator-loss` | modernization | Linear regulator that turns more into heat than a step-down converter | Loss of both at the stated current |
| `diode-rectifier` | modernization | Step-down or step-up converter with a diode where a transistor would lose less | Loss of both at the stated current |
| `series-diode` | modernization | Diode in the way of a supply | Loss against an ideal diode circuit |
| `same-value-lines` | consolidation | One value on several order lines where one of the parts covers all | Each stated rating of the kept part is at least as good, and all other words of the value are the same |
| `near-values` | consolidation | Pull resistors and bypass capacitors with needless variety | Exact smallest set of the present values, among parts with the same ratings and footprint |
| `redundant-parts` | consolidation | Two parts in series or parallel that one standard part replaces | Difference within the tolerance, and no new order line |
| `odd-value` | consolidation | Value outside the preferred numbers of IEC 60063 | Nearest member of E96 for resistors, and of E12 for capacitors |

A finding is `found` if stated facts and named limits decide it, `review` if it rests on an assumption, and `open` if a fact is missing that would decide it. Every assumption is in the evidence, and a finding with one is never `found`. A rule stays silent if it knows too little even for an assumption.

## Power circuits and their alternatives

The three `modernization` rules know the circuit from the schematic and need the load current from you. Without it they ask, and state the current at which the part turns half a watt into heat. A diode is left out if it only protects, clamps a signal or takes over the current of a coil, or if another part joins the same two nets. With it they compare the present circuit with the alternative, and report a saving of 0.2 W or more. One of more than 1 W is a warning.

Converters are solved in their steady state with [`transient::power::Converter`](switched-linear.md#converter-losses). It finds the duty cycle that delivers the load, and takes the heat of each part from the exact currents of a period. The alternative has usual parts, and the finding lists them: switches of 120 mΩ and 70 mΩ with 5 nC at 5 V for each gate, and above 3 A less resistance and more charge in proportion, edges of 10 ns, dead times of 20 ns, 500 kHz, an inductor for 30 % ripple whose winding loses 2 % of the output, and 1 mA for the control. The inductor and the frequency of the present converter are used where they are known, and its other parts are the same usual ones, so that only the rectifier differs. These numbers show the size of a gain. They do not replace the data sheet of the part that you choose.

For example, one of the open boards below has a 24 V input, a TPS54560 with a B560C diode and an 8.2 µH inductor for 5 V. For assumed loads of 2 A at 5 V and 0.4 A at 3.3 V the review gives these figures.

| Part | Now | Alternative |
| --- | --- | --- |
| Diode of the 5 V converter | 1.29 W lost in the converter | 0.85 W with a synchronous transistor |
| AP1117 from 5 V to 3.3 V | 0.68 W | 0.09 W with a step-down converter |

## What is read

- **Values:** `4k7`, `4,7K`, `10 kOhm`, `10kR`, `R005`, `0402 10k`, `0.1uF 100V`, `22uF/25V` and long names such as `CC1206_10UF_25V_10%_X7R`. `M` is a million. A capacitor without a unit has no known value, and neither has a text that can be read in two ways, such as `10,000` or `5 MOHM`. `R123` is 0.123 Ω, unless it is the reference of the part.
- **Ratings:** the fields `Tolerance`, `Voltage`, `Power`, `Dielectric` and `Case`, the value text, the footprint, and the part numbers of ceramic capacitors of Murata, TDK, Kemet, Samsung and Yageo. A resistor without a stated power takes what is usual for its size, and the finding says so. Words that are no rating, such as `3A`, `X2` or `NTC`, fields with other ratings, such as `Current`, and the name of a special drawing, such as a thermistor, stay with the part. Parts with different ones are never brought together. `same-value-lines` replaces a part with a number only if the ratings behind the number are known.
- **Supplies:** power symbols, and names such as `+3V3`, `P12V`, `VDD_1V8` and `VCC` make a net a supply. `3V3_EN`, `P1.0`, `VIN+` and `24V-` are signals, and so is any net on the switch pin of a converter. `P3V3_CLK` is a supply if a supply pin of a circuit is on it.
- **Parts that are not fitted:** the KiCad flag "Do not populate", also of a whole sheet, `DNP`, `DNF`, `NA(...)` and the like in the value, a field `DNP`, or a field `Mounted` with `No`. Parts with the flag "Exclude from bill of materials" count for all rules but those about order lines.

## Operating conditions

A schematic does not state currents, supply ranges or the capacitance of a bus. A text file does, with one statement per line.

```text
profile nasa                                 # industrial (default), nasa or ecss
net VBUS voltage 4.5..5.5V
net SDA capacitance 120pF clock 400kHz
net +3V3 current 0.8A
part U4 frequency 570kHz
part D1 drop 0.42V
accept redundant-parts R1 R2: the pair shares the power
```

| Limit | industrial | nasa | ecss |
| --- | --- | --- | --- |
| Ceramic and film capacitor, share of the rated voltage | 0.8 | 0.6 | none |
| Solid tantalum, and molded chips that can be tantalum or polymer | 0.5 | 0.5 up to 70 °C | none |
| Aluminium electrolytic | 0.9 | none | none |
| Film chip resistor, share of the power | 0.8 | 0.6 up to 70 °C | 0.5 up to 85 °C |
| Film chip resistor, share of the working voltage | 1 | 0.8 | 0.8 |

The industrial limits are those of Electra and no standard. The others are from [NASA EEE-INST-002 with addendum 1](https://nepp.nasa.gov/docuploads/FFB52B88-36AE-4378-A05B2C084B5EE2CC/EEE-INST-002_add1.pdf) and table 6-30 of [ECSS-Q-ST-30-11C Rev. 2](https://ecss.nl/wp-content/uploads/2022/07/ECSS-Q-ST-30-11C-Rev.2(23June2021).pdf). The capacitor limits of ECSS are not in the text that could be read, so that profile only reports voltages above the rating.

Accept a finding in the conditions as above, or in the schematic with a field `Electra.Accept` that holds `rule: reason` on every part of the finding. A reason is required. The report lists accepted findings, and SARIF marks them as suppressed. A field `Electra.Range` such as `9k..11k` states how far the value of a part can move, and goes before the factor of two that `near-values` assumes for a pull resistor or bypass capacitor.

## Measured on open designs

The rules ran on 64 schematics with 7,613 parts: the demo projects of KiCad 9 and 13 open hardware projects of Antmicro, Olimex, Opulo, Great Scott Gadgets and others. Files older than KiCad 9 had their version number changed for this. Some are revisions of one board: three of the ESP32-PoE and two of the RP2350pc. They gave 57 findings, besides the questions of the power rules. The author of the rules read each of them. That is no judgment by the designers, and there is no count of what the rules miss in these designs.

| Rule | Findings | Right | Doubtful |
| --- | --- | --- | --- |
| `capacitor-bias` | 26 | 26 questions | |
| `no-decoupling` | 5 | 4 | 1, a module drawn as a circuit |
| `floating-gate` | 2 | 2 | |
| `same-value-lines` | 13 | 13 | |
| `near-values` | 1 | 1 | |
| `redundant-parts` | 4 | 2 | 2, a pair that can be there to trim, and a load of 2 Ω beside its resistor |
| `odd-value` | 6 | 6 | |

The power rules asked for the current of 12 linear regulators, 9 converters with a diode and 9 diodes in a supply. All of them are what the rule takes them for.

The rules were changed while these designs were read, so the counts say how the rules do on what they were tuned with, and not what a new design will give. `capacitor-voltage`, `resistor-load`, `i2c-pull-up` and `coil-without-clamp` found nothing in them and are only covered by the tests. The largest design has 1,507 parts and 21 MB of files, and takes about 0.25 s, nearly all of it to read them.

The first version of `redundant-parts` gave 50 false findings on one board, because pairs of equal resistors share heat and capacitors on a supply have their own places. Such pairs are now left out unless the load is known. A new rule should run on real designs before it is on by default.
