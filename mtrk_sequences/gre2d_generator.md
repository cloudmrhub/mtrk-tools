# gre2d_generator.py

Generates a single-slice 2D spoiled Cartesian gradient echo (FLASH) in mtrk, one
phase-encoding line per TR. The sequence itself is built by `gradient_echo.py`, which gre2d and gre3d
share.

## Usage

```bash
conda activate mtrk
cd mtrk_sequences
python gre2d_generator.py     # writes gre2d.mtrk and gre2d.seq (Pulseq)
```

With the default parameters the matrix is 128 x 128 and the scan takes 1.3 s.

## Input parameters

All parameters are optional. Times are in µs, lengths in mm, angles in degrees.

| Parameter                | Default | Description                                                                        |
| ------------------------ | ------- | ---------------------------------------------------------------------------------- |
| `n_x`, `n_y`             | 128     | Readout pixels and phase-encoding lines, even                                      |
| `fov_mm`                 | 260     | Field of view (square)                                                             |
| `slice_thickness_mm`     | 5       | Slice thickness                                                                    |
| `te_us`                  | 3800    | Echo time, multiple of 10 µs                                                       |
| `tr_us`                  | 9800    | Repetition time, multiple of 10 µs                                                 |
| `flip_deg`               | 70      | Flip angle                                                                         |
| `bandwidth_per_pixel`    | 311     | Readout bandwidth in Hz per pixel                                                  |
| `rf_duration_us`         | 2560    | Duration of the RF pulse                                                           |
| `rf_tbw`                 | 4       | Time-bandwidth product of the pulse                                                |
| `read_spoil_cycles`      | 1       | Dephasing of the read spoiler in cycles across a pixel                             |
| `slice_spoil_cycles`     | 2       | Dephasing of the slice spoiler in cycles across a slice                            |
| `phase_spoil_cycles`     | 0       | Optional spoiler on the phase axis in cycles across a pixel, added to the rewinder |
| `rf_spoil_increment_deg` | 117     | RF spoiling phase increment                                                        |
| `dummies`                | 8       | TRs without ADC and encoding before the first readout                              |
| `readout_os`             | 2       | Readout oversampling factor                                                        |
| `system`                 | `None`  | `System` object with the hardware limits                                           |

## Sequence features

- **Slice-selective sinc excitation** with rephaser.
- **Gradient and RF spoiling:** spoilers on the read and slice axes, and a
  quadratically increasing phase of pulse and receiver.
- **Phase rewinder**, so that every TR has the same gradient moment.
- **TE and TR as equations** in the mtrk file (`set(TE)`, `set(TR)`).

## Sequence diagram

The first 12 ms of a TR.

![RF, gradient and ADC events of one TR](doc/gre2d_tr.png)

## Simulation result

`sim_brain_gre2d.jl` simulates the sequence with KomaMRI on a 3D brain phantom
with one receive coil and reconstructs the slice. The phantom has no T2*
decay or field inhomogeneity, only the fat shift. For the reconstruction the samples are placed by their
k-space trajectory with `reconstruct_with_labels` of KomaMRI. A comparison with
the previous Fourier transform of the same data:

![Previous and new reconstruction](recon_compare_gre2d.png)

```bash
julia --project=<KomaInterface.jl> sim_brain_gre2d.jl     # in mtrk_sequences
python doc/make_gre2d_figures.py                          # figures of this file
```

![Simulated 2D gradient echo](doc/gre2d_sim_result.png)

## Forced spoiling

A real voxel holds so many spins that the spoiler gradients dephase its
transverse magnetization almost completely. The simulation has only a few spins
per voxel, to limit the calculation time, and these keep part of their signal.
It carries over into the next TRs and shows up as noise-like artifacts. This is a
limitation of the simulation, not of the sequence.

`sim_brain_gre2d_forced_spoil.jl` is `sim_brain_gre2d.jl` with a KomaMRI
callback added, which scales the transverse magnetization of every spin just
before each RF pulse. KomaMRI itself is not changed.

```julia
raw = simulate(obj, seq, sys; sim_params, callbacks=(forced_spoiling(0.5),))
```

The argument is the fraction that is kept: 0.5 halves the transverse
magnetization in every TR, 0 removes all of it (ideal spoiling).

```bash
julia --project=<KomaInterface.jl> sim_brain_gre2d_forced_spoil.jl   # writes gre2d_forced_spoil.nii.gz
python doc/make_gre2d_figures.py                                     # figures of this file
```

The figure compares the two scripts with the same phantom (`us = [1,1,1]`):

![Simulation without and with forced spoiling](doc/gre2d_forced_spoil_sim_result.png)

Restrictions:

- The callback acts before **every** RF pulse. That suits this sequence, which
  has excitation pulses only, but it would destroy the signal of a spin echo at
  its refocusing pulse.
- The spoiling is imposed, so this simulation cannot tell whether the spoiler
  gradients and the RF spoiling of a sequence are sufficient.
