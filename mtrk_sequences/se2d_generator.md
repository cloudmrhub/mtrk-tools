# se2d_generator.py

Generates a 2D single-slice Cartesian spin echo sequence in mtrk: one
phase-encoding line per TR. The sequence itself is built by `spin_echo.py`,
which se2d, se2dms and se3d share.

## Usage

```bash
conda activate mtrk
cd mtrk_sequences
python se2d_generator.py     # writes se2d.mtrk and se2d.seq (Pulseq)
```

```python
from se2d_generator import se2d_generator

sequence = se2d_generator(te_us=80000, tr_us=500000)   # returns a PulseSequence
```

With the default parameters the matrix is 128 x 128 and the scan takes 10:40 min.

## Input parameters

All parameters are optional. Times are in µs, lengths in mm, angles in degrees.

| Parameter             | Default | Description                                                           | Constraints                          |
| --------------------- | ------- | --------------------------------------------------------------------- | ------------------------------------ |
| `n_x`                 | 128     | Pixels along the readout (before oversampling)                        | Even                                 |
| `n_y`                 | 128     | Phase-encoding lines                                                  | Even                                 |
| `fov_mm`              | 260     | Field of view (square)                                                |                                      |
| `slice_thickness_mm`  | 5       | Slice thickness                                                       |                                      |
| `te_us`               | 20000   | Echo time                                                             | Multiple of 20 µs                    |
| `tr_us`               | 5000000 | Repetition time                                                       | Multiple of 10 µs                    |
| `flip_exc_deg`        | 90      | Flip angle of the excitation                                          |                                      |
| `flip_ref_deg`        | 180     | Flip angle of the refocusing pulse                                    |                                      |
| `bandwidth_per_pixel` | 781.25  | Readout bandwidth in Hz per pixel                                     | Rounded to a possible ADC dwell time |
| `rf_duration_us`      | 2560    | Duration of both RF pulses                                            |                                      |
| `rf_tbw`              | 4       | Time-bandwidth product used for the slice gradient                    | See below                            |
| `crusher_cycles`      | 5       | Dephasing across the slice, in cycles, of each crusher and the spoiler |                                      |
| `readout_os`          | 2       | Readout oversampling factor                                           |                                      |
| `system`              | `None`  | `System` object with the hardware limits, the defaults if `None`      |                                      |

Too short a TE or TR raises an error which gives the minimum.

`rf_tbw` does not change the pulse, which is a sinc with one side lobe on each
side and a time-bandwidth product of about 4. It only sets the amplitude of the
slice gradient, so another value changes the real slice thickness.

## Sequence features

- **Slice-selective excitation and refocusing** with the same sinc pulse shape.
- **Crushers** on all three axes on both sides of the refocusing pulse.
- **Phase rewinder and slice spoiler** after the readout.
- **Linear phase-encoding order**, ky from -64 to 63 with the default matrix.
- **TE and TR as equations** in the mtrk file (`set(TE)`, `set(TR)`). Changing
  them there does not repeat the minimum TE and TR checks.

The mdh entry `line` holds the phase-encoding index.

## Sequence diagram

The first 30 ms of a TR; nothing happens in the rest of it.

![RF, gradient and ADC events of one TR](doc/se2d_tr.png)

## Simulation result

`sim_brain_se2d.jl` reads `se2d.mtrk`, simulates it with KomaMRI on a slice of
the 3D brain phantom with one receive coil. For the reconstruction the samples are placed by their
k-space trajectory with `reconstruct_with_labels` of KomaMRI. A comparison with
the previous Fourier transform of the same data:

![Previous and new reconstruction](recon_compare_se2d.png)

```bash
julia --project=<KomaInterface.jl> sim_brain_se2d.jl     # in mtrk_sequences
```

It saves the image as `se2d.nii.gz` next to itself. The whole run took about
8 minutes on the development machine.

![Simulated spin echo image](doc/se2d_sim_result.png)

## Figures

The figures are made by `doc/make_se2d_figures.py` from `se2d.mtrk` and the
image saved by the simulation:

```bash
python doc/make_se2d_figures.py [path/to/se2d.nii.gz]
```
