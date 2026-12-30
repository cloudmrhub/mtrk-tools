# se3d_generator.py

Generates a 3D Cartesian spin echo sequence in mtrk: slab-selective excitation
and refocusing, one phase-encoding line per TR. The sequence itself is built by `spin_echo.py`, which se2d, se2dms and
se3d share.

## Usage

```bash
conda activate mtrk
cd mtrk_sequences
python se3d_generator.py     # writes se3d.mtrk and se3d.seq (Pulseq)
```

With the default parameters the matrix is 128 x 128 x 6 and the scan takes
85:20 min: 8 partitions are encoded and 6 kept.

## Input parameters

All parameters are optional. Times are in µs, lengths in mm, angles in degrees.

| Parameter | Default | Description |
| --- | --- | --- |
| `n_x`, `n_y` | 128 | Readout pixels and phase-encoding lines, even |
| `n_z` | 6 | Partitions of the excited slab, even |
| `fov_mm` | 260 | Field of view (square) |
| `partition_thickness_mm` | 5 | Partition thickness; `n_z` times this is encoded |
| `slab_factor` | 1 | Width of the excited slab relative to `n_z` partitions |
| `slice_oversampling` | 33.3 | Additional encoded partitions in percent |
| `refocus_slab_factor` | 2 | Width of the refocused slab relative to the excited one |
| `te_us` | 20000 | Echo time, multiple of 20 µs |
| `tr_us` | 5000000 | Repetition time, multiple of 10 µs |
| `flip_exc_deg`, `flip_ref_deg` | 90, 180 | Flip angles |
| `bandwidth_per_pixel` | 781.25 | Readout bandwidth in Hz per pixel |
| `rf_duration_us` | 2560 | Duration of both RF pulses |
| `rf_tbw` | 6 | Time-bandwidth product of the SLR pulses |
| `crusher_cycles` | 5 | Dephasing in cycles of each crusher and the spoiler |
| `readout_os` | 2 | Readout oversampling factor |
| `system` | `None` | `System` object with the hardware limits |

## Sequence features

- **Slab-selective excitation and refocusing** with the SLR design of the
  MPRAGE (small tip, least squares).
- **Partition encoding** in the outer loop, rewound after the readout.
- **Crushers** on all three axes around the refocusing pulse.
- **Slabs and oversampling as in the MPRAGE:** 30 mm are excited, 60 mm
  refocused and 40 mm encoded. In a calculation of the pulse profiles the outer
  two of the 6 kept partitions have about 72 % of the central signal, the next
  ones 95 %. A `slab_factor` above 1 raises this, at the cost of more signal
  folding in from outside the encoded partitions.
- **TE and TR as equations** in the mtrk file (`set(TE)`, `set(TR)`).

The mdh entry `line` holds the phase-encoding index, `partition` that of the
partition.

## Sequence diagram

The first 30 ms of a TR; nothing happens in the rest of it.

![RF, gradient and ADC events of one TR](doc/se3d_tr.png)

## Simulation result

`sim_brain_se3d.jl` simulates the sequence with KomaMRI on a 3D brain phantom
with one receive coil and reconstructs the slab.

The images are reconstructed with `reconstruct_with_labels` of KomaMRI, see
`recon_helpers.jl`.

```bash
julia --project=<KomaInterface.jl> sim_brain_se3d.jl     # in mtrk_sequences
python doc/make_se3d_figures.py                          # figures of this file
```

![Simulated 3D spin echo partitions](doc/se3d_sim_result.png)
