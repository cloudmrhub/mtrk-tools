# flair_generator.py

Generates a 2D multislice T2-weighted FLAIR sequence in mtrk: a slice-selective
adiabatic inversion, the inversion time TI, fat saturation and a turbo spin echo
(TSE) readout. The default parameters follow a Siemens XA60 T2-FLAIR TSE
protocol as set up at NYU on a 3T Prisma scanner, without parallel imaging and
without VERSE.

## Usage

```bash
conda activate mtrk
cd mtrk_sequences
python flair_generator.py        # writes flair.mtrk and flair.seq (Pulseq)
```

```python
from flair_generator import flair_generator

sequence = flair_generator(n_slices=20, fat_sat=False)   # returns a PulseSequence
```

With the default parameters the generator reports an echo spacing of 7.78 ms, an
effective TE of 93.36 ms and a scan time of 5:06 min.

The waveform, RF pulse and file-entry helpers are in `sequence_helpers.py`.

## Input parameters

All parameters are optional. Times are in µs, lengths in mm, angles in degrees.

### Geometry and sampling

| Parameter             | Default | Description                                                                                                                                               | Constraints                     |
| --------------------- | ------- | --------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------- |
| `n_x`                 | 320     | Samples along the readout, before oversampling                                                                                                            |                                 |
| `n_y`                 | 256     | Phase-encoding lines                                                                                                                                      | Multiple of `echo_train_length` |
| `n_slices`            | 2       | Number of slices                                                                                                                                          | Multiple of `concatenations`    |
| `fov_mm`              | 220     | Field of view; one value, or a tuple (readout, phase)                                                                                                     |                                 |
| `slice_thickness_mm`  | 5       | Nominal slice thickness                                                                                                                                   |                                 |
| `slice_gap_mm`        | 0.5     | Gap between neighboring slices                                                                                                                            |                                 |
| `readout_os`          | 2       | Readout oversampling factor                                                                                                                               |                                 |
| `bandwidth_per_pixel` | 274     | Readout bandwidth [Hz/pixel]. The dwell time is rounded to the ADC raster, which gives 274.12 Hz. `None` uses the default dwell time of the readout block | Positive or `None`              |

### Contrast and timing

| Parameter           | Default | Description                                                                                                                     | Constraints                                                                            |
| ------------------- | ------- | ------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------- |
| `te_us`             | 93000   | Requested effective TE. The echo closest to it samples the k-space center, so the obtained TE is a multiple of the echo spacing | Within the echo train                                                                  |
| `ti_us`             | 2500000 | Inversion time, center of the inversion to center of the excitation                                                             | Multiple of the gradient raster (10 µs); long enough for all slices of a concatenation |
| `tr_us`             | 9000000 | Repetition time, from one inversion of a slice to the next                                                                      | Multiple of 10 µs; long enough for TI and the readouts                                 |
| `echo_train_length` | 16      | Echoes per excitation (turbo factor)                                                                                            | Even; divides `n_y`                                                                    |
| `echo_spacing_us`   | 7780    | Time between echoes. `None` uses the shortest possible one (7.14 ms with the other defaults)                                    | Multiple of 20 µs; at least the shortest one                                           |
| `concatenations`    | 2       | Number of interleaved slice groups, each with its own TRs                                                                       | Divides `n_slices`                                                                     |
| `dummies`           | 1       | TRs without ADC at the start of each concatenation                                                                              | 0 or more                                                                              |

### RF pulses and fat saturation

| Parameter              | Default | Description                                                                    |
| ---------------------- | ------- | ------------------------------------------------------------------------------ |
| `flip_exc_deg`         | 90      | Excitation flip angle                                                          |
| `flip_ref_first_deg`   | 165     | Flip angle of the first refocusing pulse                                       |
| `flip_ref_deg`         | 150     | Flip angle of all further refocusing pulses                                    |
| `fat_sat`              | `True`  | Switches the fat saturation module on or off                                   |
| `flip_fat_deg`         | 111.8   | Flip angle of the fat saturation pulse                                         |
| `exc_duration_us`      | 1536    | Duration of the excitation pulse                                               |
| `ref_duration_us`      | 2048    | Duration of the refocusing pulses                                              |
| `inv_duration_us`      | 10240   | Duration of the inversion pulse                                                |
| `fat_duration_us`      | 5120    | Duration of the fat saturation pulse                                           |
| `exc_tbw`              | 3.7     | Time-bandwidth product of the excitation pulse                                 |
| `ref_tbw`              | 2.6     | Time-bandwidth product of the refocusing pulses                                |
| `exc_thickness_factor` | 1.68    | Width of the excitation in the slice gradient, relative to the slice thickness |
| `ref_thickness_factor` | 1.07    | The same for the refocusing pulses                                             |
| `inv_thickness_factor` | 2.31    | The same for the inversion pulse                                               |
| `inv_beta`             | 674.35  | Amplitude modulation parameter of the hyperbolic secant inversion [rad/s]      |
| `inv_mu`               | 5.0     | Frequency modulation parameter of the hyperbolic secant inversion              |
| `inv_b1_hz`            | 497.0   | Peak B1 of the inversion pulse [Hz]                                            |

The thickness factors reproduce the simulated slice profiles of the Siemens
protocol, which is why they differ from 1.

### Hardware

| Parameter | Default | Description                                                                                                                                                                                                      |
| --------- | ------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `system`  | `None`  | `System` object with the hardware limits. `None` uses `System()`: 45 mT/m, 200 mT/m/ms, RF dead time 100 µs, RF ringdown 20 µs, ADC dead time 10 µs, gradient raster 10 µs, RF sample spacing 20 µs, B0 = 2.89 T |

## Sequence features

- **Inversion recovery for CSF suppression:** slice-selective hyperbolic secant
  adiabatic inversion, followed by a spoiler.
- **Interleaved multislice acquisition:** within a TR all slices of a
  concatenation are inverted one after the other, and read out after TI in the
  same order and with the same spacing, so every slice has the same TI. The
  slices are divided over the concatenations in an interleaved way.
- **Fat saturation:** Gaussian pulse at -3.3 ppm (-406 Hz at 2.89 T) between two
  spoilers of opposite polarity. It is played after the inversion spoiler and
  again directly before the excitation.
- **Turbo spin echo readout:** CPMG condition (refocusing pulses 90° out of phase
  with the excitation), with a separate flip angle for the first refocusing
  pulse.
- **SLR excitation and refocusing pulses**, each with its own slice-selection
  gradient.
- **Spoiling:** crushers on both sides of every refocusing pulse (4π across the
  slice), spoilers before the excitation and at the end of the echo train.
- **Phase rewinding** after every readout.
- **Two-sided phase-encoding order** as in the Siemens protocol, which puts the
  k-space center at the effective TE (see below).
- **Dummy TRs** without ADC to approach the steady state.
- **TI and TR as equations** in the mtrk file (`set(TI)`, `set(TR)`), so the
  delays follow the values in the settings.
- **Hardware limits** are stored in the `system` section of the file and checked
  during the conversion to Pulseq.

### Phase-encoding order

The first `n_a` shots go through k-space upwards from its negative edge, in a
block of `n_a` lines per echo. The other `n_b = n_shots - n_a` shots go downwards
from the positive edge. With the line `k` counted from the k-space center, echo
`e` of shot `s` is

```
k = -n_y/2 + e*n_a + s               for s < n_a
k =  n_y/2 - (e+1)*n_b + (s - n_a)   for s >= n_a
```

With the default parameters `n_a = 11`, `n_b = 5` and echo 12 samples the center.
If the effective echo is so early in the train that no such split exists (for
example `te_us=20000`), every echo gets a block of `n_shots` lines in cyclic
order.

**For reconstruction:** the mdh counters cannot express this order. In the file
`segment` holds the shot and `slice` the position of the slice within its
concatenation. The data have to be reordered with the equations
`equation_pe_<echo>`, as `sim_brain_flair.jl` does.

## One TR

One TR of a concatenation with the default parameters (one slice per
concatenation): the inversion with its spoiler and a fat saturation module, the
wait until TI = 2.5 s, the readout, and the recovery until TR = 9 s. With more
slices per concatenation, all inversions are played one after the other, followed
by all readouts.

![RF, gradient and ADC events of one TR](doc/flair_tr.png)

## Readout train

Fat saturation, excitation and the 16 echoes of the first shot. The phase
encoding gradients change from echo to echo and are rewound after each readout.
Times are relative to the center of the excitation; echo 12, at 93.36 ms, is the
one at the effective TE.

![RF, gradient and ADC events of one FLAIR echo train](doc/flair_readout_train.png)

## Simulation result

`sim_brain_flair.jl` reads `flair.mtrk`, simulates it with
KomaMRI on a 3D brain phantom (with 3 T relaxation times and fat off resonance)
and reconstructs the images:

The images are reconstructed with `reconstruct_with_labels` of KomaMRI, see
`recon_helpers.jl`.

```bash
julia --project=<KomaInterface.jl> sim_brain_flair.jl     # in mtrk_sequences
```

The script needs the Julia environment of KomaInterface.jl. It saves the images
as NIfTI files next to itself.

![Simulated FLAIR images of the two slices](doc/flair_sim_result.png)

The two slices of the default protocol. CSF is nulled by the inversion, and gray
matter is slightly brighter than white matter, as expected for T2 weighting. The
bright outer rim is skin: the simulation keeps the long T2 of the phantom for it
(329 ms). The display window is chosen for the brain, so the skin is clipped.

## Figures

The figures are made by `doc/make_flair_figures.py` from `flair.mtrk` and the image
saved by `sim_brain_flair.jl`:

```bash
python doc/make_flair_figures.py [path/to/flair.nii.gz]
```

Without an argument it reads `flair.nii.gz` in `mtrk_sequences`.
