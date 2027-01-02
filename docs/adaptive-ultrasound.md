# Adaptive ultrasonic electronics

AC 0.16 and Circuit 0.20 exchange Aequitas 0.14.6 quantities. Stack transmit and receive gains use distinct complex pressure per volt and volts per pressure types. Detector responsivity, photon flux, noise-equivalent power and detectivity use the provider types.

## Design and control

Handle errors from select_best for a single reflection objective. For power delivery, use matching::control::Corner and Limits with AdaptiveBank::optimize. Supply open-circuit RMS voltage and the complex impedance seen by the network including cable effects. A 50 Ω source driving 25 − j250 Ω with a +j250 Ω inductor at Q 10 gives zero reflection and 50% gain. Q 100 delivers 83.25% of the available source power. Neither value specifies radiated acoustic power.

Use manufacturing_yield with one bank and its complete set of corners per manufactured unit. Keep correlated material or temperature draws together. Fixed yield counts each preset independently. Calibrated yield admits one setting per unit across all its corners. Counts apply only to the supplied sample set.

Controller::update takes elapsed and measurement times. Missing or stale observations inhibit drive. Treat any error as inhibit. A switch command starts blanking. This simulates an ideal switch, without physical position confirmation. A feasible state still needs transient stress, settling, thermal and receiver qualification. The device model estimates edge settling under simultaneous current and slew limits. The source stamp approximates dead time with a hold interval.

## Data boundaries

SampledDriveView borrows ordered timestamps and voltages. Choose Hold for DC bias, Zero for finite bursts and Reject for mandatory coverage. Use replace_drive to validate an owned replacement before committing it. Use quantize_into with independent caller buffers or borrow input directly in unquantized mode. Check finite-gain TIA damping feasibility with try_synthesize_cf_for_damping before constructing the readout.

## Reproduction

Run from the workspace root with ngspice on PATH or a Linux installation of libngspice.so.0.

```sh
set -o pipefail
cargo run --locked --release -p electra-ac --example matching_reference | python3 scripts/matching-reference.py
cargo test --locked -p electra-ac --test matching --test manufacturing --test mems_dielectric --test piezo_stack --test bvd_modes
cargo test --locked -p electra-circuit --test ultrasound_tx_rx --test ultrasound_receiver --test detectors_readout --test piezo_modal_array
```

The AC comparison uses independent series RLC decks at 220 kHz, 1 MHz, 2 MHz and 4 MHz, each at three relative frequencies and two Q values. It does not validate nonlinear switch dynamics or material parameters.

## Qualification limits

The manufacturing test uses deterministic synthetic lots with correlated shifts, multiple thermal offsets and frequency-dependent component loss. The controller tests include stale observations, abrupt detuning and recovery. Passing these scenarios provides a regression check. Estimating production yield requires measured joint distributions and independent validation lots.

Use peak sinusoidal voltage in dielectric_loss_power. For detectors, energy_fwhm models Fano and input charge fluctuations at a specified interaction depth. Integrate TIA noise with output_noise_rms over a resolved frequency grid. The integral excludes out-of-band contributions. Refine the grid around resonances before using the estimate.

Run `python3 scripts/qualify-frontend.py` to compare caller-owned and allocating paths in an optimized external consumer.
