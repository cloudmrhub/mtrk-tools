# gre3d_generator.py

Generates a 3D spoiled Cartesian gradient echo (FLASH) in mtrk with slab-selective
excitation, one phase-encoding line per TR. The sequence itself is built by `gradient_echo.py`, which gre2d and gre3d
share.

## Usage

```bash
conda activate mtrk
cd mtrk_sequences
python gre3d_generator.py     # writes gre3d.mtrk and gre3d.seq (Pulseq)
```

With the default parameters 22 partitions of 128 x 128 are encoded, 16 are
kept, and the scan takes 59 s.

## Input parameters

All parameters are optional. Times are in µs, lengths in mm, angles in degrees.
The defaults are meant for T1 weighting at 3 T.

| Parameter                | Default | Description                                                                        |
| ------------------------ | ------- | ---------------------------------------------------------------------------------- |
| `n_x`, `n_y`             | 128     | Readout pixels and phase-encoding lines, even                                      |
| `n_z`                    | 16      | Partitions of the excited slab, even                                               |
| `fov_mm`                 | 260     | Field of view (square)                                                             |
| `partition_thickness_mm` | 3       | Partition thickness                                                                |
| `te_us`                  | 3800    | Echo time, multiple of 10 µs; fat and water are in phase                           |
| `tr_us`                  | 9800    | Repetition time, multiple of 10 µs                                                 |
| `flip_deg`               | 9       | Flip angle                                                                         |
| `bandwidth_per_pixel`    | 311     | Readout bandwidth in Hz per pixel                                                  |
| `rf_duration_us`         | 1280    | Duration of the RF pulse                                                           |
| `rf_tbw`                 | 6       | Time-bandwidth product of the pulse                                                |
| `read_spoil_cycles`      | 1       | Dephasing of the read spoiler in cycles across a pixel                             |
| `slice_spoil_cycles`     | 2       | Dephasing of the slice spoiler in cycles across a partition                        |
| `phase_spoil_cycles`     | 0       | Optional spoiler on the phase axis in cycles across a pixel, added to the rewinder |
| `rf_spoil_increment_deg` | 117     | RF spoiling phase increment                                                        |
| `dummies`                | 128     | TRs without ADC and encoding before the first readout                              |
| `readout_os`             | 2       | Readout oversampling factor                                                        |
| `slice_oversampling`     | 33.3    | Additional encoded partitions in percent                                           |
| `system`                 | `None`  | `System` object with the hardware limits                                           |

## Sequence features

- **Slab-selective excitation** with the SLR design of the MPRAGE.
- **Partition encoding** in the outer loop, combined with the slab rephaser and
  the spoiler on the slice axis.
- **Gradient and RF spoiling:** spoilers on the read and slice axes, and a
  quadratically increasing phase of pulse and receiver.
- **Phase rewinder**, so that every TR has the same gradient moment.
- **TE and TR as equations** in the mtrk file (`set(TE)`, `set(TR)`).

## Sequence diagram

The first 12 ms of a TR.

![RF, gradient and ADC events of one TR](doc/gre3d_tr.png)

## Simulation result

`sim_brain_gre3d.jl` simulates the sequence with KomaMRI on a 3D brain phantom
with one receive coil and reconstructs the slab. The phantom has no T2*
decay or field inhomogeneity, only the fat shift.

The images are reconstructed with `reconstruct_with_labels` of KomaMRI, see
`recon_helpers.jl`.

```bash
julia --project=<KomaInterface.jl> sim_brain_gre3d.jl     # in mtrk_sequences
python doc/make_gre3d_figures.py                          # figures of this file
```

![Simulated 3D gradient echo](doc/gre3d_sim_result.png)

## Forced spoiling

A real voxel holds so many spins that the spoiler gradients dephase its
transverse magnetization almost completely. The simulation has only a few spins
per voxel, to limit the calculation time, and these can keep part of their
signal. It carries over into the next TRs and shows up as artifacts. This is a
limitation of the simulation, not of the sequence.

`sim_brain_gre3d_forced_spoil.jl` is `sim_brain_gre3d.jl` with a KomaMRI
callback added, which scales the transverse magnetization of every spin just
before each RF pulse. KomaMRI itself is not changed.

```julia
raw = simulate(obj, seq, sys; sim_params, callbacks=(forced_spoiling(0.333),))
```

The argument is the fraction that is kept: 0.333 reduces the transverse
magnetization in every TR, 0 removes all of it (ideal spoiling).

```bash
julia --project=<KomaInterface.jl> sim_brain_gre3d_forced_spoil.jl   # writes gre3d_forced_spoil.nii.gz
python doc/make_gre3d_figures.py                                     # figures of this file
```

The figure compares three slices of the two scripts with the same phantom:

![Simulation without and with forced spoiling](doc/gre3d_forced_spoil_sim_result.png)

Restrictions:

- The callback acts before **every** RF pulse. That suits this sequence, which
  has excitation pulses only, but it would destroy the signal of a spin echo at
  its refocusing pulse.
- The spoiling is imposed, so this simulation cannot tell whether the spoiler
  gradients and the RF spoiling of a sequence are sufficient.
