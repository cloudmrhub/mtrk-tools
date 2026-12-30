# se2dms_generator.py

Generates a 2D multislice Cartesian spin echo sequence in mtrk: contiguous
slices, interleaved within the TR (odd slices first), one phase-encoding line
of each slice per TR. The sequence itself is built by `spin_echo.py`, which se2d, se2dms and
se3d share.

## Usage

```bash
conda activate mtrk
cd mtrk_sequences
python se2dms_generator.py     # writes se2dms.mtrk and se2dms.seq (Pulseq)
```

With the default parameters there are 6 slices of 128 x 128 and the scan takes
10:40 min. The slices share the TR equally, rounded down to the gradient raster
(833330 µs each, so the TR is 20 µs short of 5 s).

## Input parameters

All parameters are optional. Times are in µs, lengths in mm, angles in degrees.

| Parameter | Default | Description |
| --- | --- | --- |
| `n_x`, `n_y` | 128 | Readout pixels and phase-encoding lines, even |
| `n_slices` | 6 | Number of contiguous slices, centred on the isocentre |
| `fov_mm` | 260 | Field of view (square) |
| `slice_thickness_mm` | 5 | Slice thickness; there is no gap |
| `te_us` | 20000 | Echo time, multiple of 20 µs |
| `tr_us` | 5000000 | Repetition time, multiple of 10 µs |
| `flip_exc_deg`, `flip_ref_deg` | 90, 180 | Flip angles |
| `bandwidth_per_pixel` | 781.25 | Readout bandwidth in Hz per pixel |
| `rf_duration_us` | 2560 | Duration of both RF pulses |
| `rf_tbw` | 4 | Time-bandwidth product used for the selection gradient; the sinc pulse has about 4 |
| `crusher_cycles` | 5 | Dephasing in cycles of each crusher and the spoiler |
| `readout_os` | 2 | Readout oversampling factor |
| `system` | `None` | `System` object with the hardware limits |

## Sequence features

- **Slice-selective excitation and refocusing**, moved by a frequency offset
  per slice, from low to high z.
- **Crushers** on all three axes around the refocusing pulse.
- **Phase rewinder and slice spoiler** after the readout.
- **TE and TR as equations** in the mtrk file (`set(TE)`, `set(TR)`).

The mdh entry `line` holds the phase-encoding index.

## Sequence diagram

The first 30 ms of a TR; nothing happens in the rest of it.

![RF, gradient and ADC events of one TR](doc/se2dms_tr.png)

## Simulation result

`sim_brain_se2dms.jl` simulates the sequence with KomaMRI on a 3D brain
phantom with one receive coil and reconstructs each slice.

The images are reconstructed with `reconstruct_with_labels` of KomaMRI, see
`recon_helpers.jl`.

```bash
julia --project=<KomaInterface.jl> sim_brain_se2dms.jl     # in mtrk_sequences
python doc/make_se2dms_figures.py                          # figures of this file
```

![Simulated multislice spin echo images](doc/se2dms_sim_result.png)
