# Open-LIFU transmit module

`crates/electra-circuit/examples/openwater_transmit.rs` simulates one Openwater transmit module: the ±60 V supply, the capacitors of each rail, 64 current-limited TX7332 outputs, the ground clamp and the elements. All channels switch in phase, which is the worst case for the supply.

```sh
cargo run --release -p electra-circuit --example openwater_transmit
```

## Where the values come from

| Value | Source |
| --- | --- |
| Rail capacitors, one TX7332 output per element, no series part between them | [openlifu-electrical](https://github.com/OpenwaterHealth/openlifu-electrical) at `bba984d`: board 710-00003 and its parts list, array flex 710-00001 |
| Element 4.7 mm × 4.7 mm, 155 kHz and 400 kHz, 2,650 and 3,500 Pa/V | [openlifu-sample-database](https://github.com/OpenwaterHealth/openlifu-sample-database) |
| ±60 V supply | Document ER-00015 in [openwater-docs](https://github.com/OpenwaterHealth/openwater-docs) |
| 66 % pulse duty | [openlifu-sdk](https://github.com/OpenwaterHealth/openlifu-sdk) |
| Limits of 1.2 A for a pulse and 0.5 A for the clamp | [TX7332 product page](https://www.ti.com/product/TX7332) |

The hardware files are under CERN-OHL-S-2.0. The example uses component values as facts and copies no drawing.

No Butterworth–Van Dyke values of the element were found in Openwater's public repositories on 23 December 2026. The example computes them with `piezo::Plate` from the element size and textbook PZT-4 constants. The 10 Ω on-resistance, the 15 pF of wiring, the cable and the board inductance are assumptions and are marked `ASSUMED` in the source.

## Results

| Array | Mechanical quality | Rm (Ω) | Pressure per volt (Pa/V) | Published (Pa/V) | Supply power, 64 channels (W) |
| --- | --- | --- | --- | --- | --- |
| 155 kHz | 500 (PZT-4) | 4,928 | 3,915 | 2,650 | 30.1 |
| 155 kHz | 63 (fitted) | 7,287 | 2,650 | 2,650 | 21.0 |
| 400 kHz | 500 (PZT-4) | 740 | 9,968 | 3,500 | 193 |
| 400 kHz | 18 (fitted) | 2,131 | 3,500 | 3,500 | 73.9 |

Powers are for the time in which the module transmits, from an ideal supply. The console gives at most 110 W (ER-00015), so it could not supply the unfitted 400 kHz case. The 155 kHz element is a pillar about twice as tall as wide, for which the model is meant; without a fit it gives 1.5 times the published value. The 400 kHz element is about as wide as thick, so its modes couple and the unfitted value has no meaning. A fitted quality stands for every loss and matching layer that the files do not describe. It is not a material constant.

### Small rail capacitors

The schematic labels 14 capacitors on each rail 0.1 µF and two 0.22 µF. The parts list differs, and it contradicts itself for the 14: its text says 1000 pF, but its part number GMC04CG101G200NT is a 100 pF part. For the two it gives C0402C221J2GAC, 220 pF. That is 1.84 µF, 14.4 nF or 1.84 nF next to the chips.

| Small capacitors | Rail swing at the chips (V peak to peak) | Change in pressure |
| --- | --- | --- |
| Schematic labels | 0.2 to 0.6 | reference |
| Text of the parts list | 11 to 21 | below 0.3 % |
| Part numbers of the parts list | 37 to 71 | below 0.3 % |

The range covers 0.5 to 5 nH between the 1 µF capacitors and the chips. The model switches at once, while a real output needs a few nanoseconds, so the swing is an upper estimate. The capacitors between each rail and the floating supply pins of the chips (sheet 8, 0.22 µF in the schematic and 220 pF in the parts list) are not modelled. Which parts are on built boards is not known from the files.

## Use measured values

Replace `element` with `BvdLoad::from_resonances` and the clamped capacitance, both resonances and the motional resistance of an impedance sweep. `BvdLoad::with_modes` takes several modes.
