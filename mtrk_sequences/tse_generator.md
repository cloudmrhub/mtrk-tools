# tse_generator.py

Generates a 2D multislice T2-weighted turbo spin echo (TSE) sequence in mtrk
with SPAIR fat suppression, a saturation band, a flip-back pulse and parallel
imaging with a separate reference scan. It emulates the Siemens XA60 protocol
"AX T2 FS" of a knee examination. Differences to the Siemens sequence: SLR pulses
on constant slice gradients instead of VERSE, and no noise scan.

## Usage

```bash
conda activate mtrk
cd mtrk_sequences
python tse_generator.py        # writes tse.mtrk and tse.seq (Pulseq)
```

```python
from tse_generator import tse_generator

sequence = tse_generator(accel=1, sat_band=False)   # returns a PulseSequence
```

With the default parameters the sequence has 11 shots of 13 echoes, an effective
TE of 55.12 ms and takes 1:19 min plus 1.06 s for the reference scan.

The waveform, RF pulse and file-entry helpers are in `sequence_helpers.py`.

## Input parameters

All parameters are optional. Times are in µs, lengths in mm, angles in degrees.
Flip angles are rounded to whole degrees in the file.

### Geometry and sampling

| Parameter | Default | Description | Constraints |
|---|---|---|---|
| `base_resolution` | 272 | Pixels along the readout (before 2x oversampling) | |
| `phase_resolution` | 0.75 | Phase-encoding lines in the field of view, relative to `base_resolution` (204 lines) | |
| `phase_oversampling` | 0.38 | Additional encoded field of view along the phase encoding direction, as a fraction | |
| `fov_mm` | 140 | Field of view along the readout | |
| `n_slices` | 4 | Number of slices | At least 1; all have to fit into TR |
| `slice_thickness_mm` | 3 | Slice thickness | |
| `slice_gap_mm` | 0.3 | Gap between neighboring slices | |
| `dwell_us` | 12.4 | Dwell time of a pixel; the ADC dwell time is half of it. The default gives 297 Hz/pixel | |

### Contrast and timing

| Parameter | Default | Description | Constraints |
|---|---|---|---|
| `te_us` | 55000 | Requested effective TE. The echo closest to it samples the k-space center | Within the echo train |
| `tr_us` | 6550000 | Repetition time | Multiple of 10 µs; at least `n_slices` × 172.36 ms with the default echo train |
| `echo_train_length` | 13 | Echoes per excitation (turbo factor) | At least 2 |
| `echo_spacing_us` | 6890 | Time between echoes | Multiple of 10 µs; at least 6890 µs with the default readout |
| `dummies` | 1 | TRs without ADC between the reference scan and the imaging scan | 0 or more |

### Parallel imaging

| Parameter | Default | Description | Constraints |
|---|---|---|---|
| `accel` | 2 | Undersampling factor along the phase encoding direction. 1 gives a fully sampled scan without reference scan | Positive integer |
| `ref_lines` | 64 | Lines of the reference scan | |
| `ref_resolution` | 64 | Samples along the readout of the reference scan | |

### RF pulses and preparation

| Parameter | Default | Description |
|---|---|---|
| `flip_exc_deg` | 90 | Excitation and flip-back flip angle |
| `flip_ref_first_deg` | 152.5 | Flip angle of the first refocusing pulse, also used by the flip-back |
| `flip_ref_deg` | 125 | Flip angle of all further refocusing pulses |
| `flip_back` | `True` | Restores the remaining transverse magnetization at the end of the echo train |
| `fat_sat` | `True` | SPAIR fat suppression |
| `sat_band` | `True` | Saturation band parallel to the slices |
| `sat_position_mm` | 91.55 | Position of the saturation band along the slice direction |
| `sat_thickness_mm` | 40 | Thickness of the saturation band |

The flip angles of the reference scan (90°, 100°, 20°) are fixed.

### Hardware

| Parameter | Default | Description |
|---|---|---|
| `system` | `None` | `System` object with the hardware limits. `None` uses `System()`: 45 mT/m, 200 mT/m/ms, RF dead time 100 µs, RF ringdown 20 µs, ADC dead time 10 µs, gradient raster 10 µs, RF sample spacing 20 µs, B0 = 2.89 T |

## Sequence features

- **Parallel imaging reference scan** before the imaging scan, one echo train per
  slice (see below).
- **Dummy TRs** without ADC to approach the steady state.
- **Interleaved multislice acquisition:** all slices are acquired in every TR,
  the even-numbered ones first (slices 2, 4, 1, 3 with four slices). They are
  spread evenly over TR, one every `TR / n_slices` (1.6375 s by default), so that
  a slice has time to recover from the pulses of its neighbours.
- **SPAIR fat suppression:** hyperbolic secant inversion of the fat resonance
  (-3.3 ppm), followed by a spoiler; the excitation follows about 61 ms after it.
- **Saturation band** with its own SLR pulse, followed by spoilers on all axes.
- **Turbo spin echo readout:** CPMG condition, a separate flip angle for the
  first refocusing pulse, crushers around the refocusing pulses and the readout.
- **Flip-back:** an additional refocusing pulse and a 90° pulse with opposite
  phase at the end of the echo train, followed by a spoiler.
- **Phase rewinding** after every readout.
- **Two-sided phase-encoding order** which puts the k-space center at the
  effective TE.
- **Phase oversampling:** 285 lines in k-space, of which every second one (143)
  is acquired.
- **TR as an equation** in the mtrk file (`set(TR)`).

### Phase-encoding order

The acquired lines are counted by `i` from -71 to 71; the phase-encoding line is
`accel*i`. The first `n_a` shots go upwards through k-space, a block of `n_a`
lines per echo, and the other `n_b` shots go downwards. Echo `e` of shot `s`
measures, wrapped into the range of `i`,

```
i = start + e*n_a + s                for s < n_a
i = start - (e+1)*n_b + (s - n_a)    for s >= n_a
```

With the default parameters `n_a = 10`, `n_b = 1`, `start = -75` and echo 8
samples the center.

**For reconstruction:** in the file, the mdh counter `segment` holds the shot and
`slice` the loop index of the slice. `settings` holds `etl`, `shots`, `n_a`,
`pe_start` and the matrix sizes; `line_index()` of `tse_generator.py` gives the
line, and `sim_brain_tse.jl` shows the full reconstruction.

## Sequence diagrams

### Whole sequence

The reference scan of all four slices (1.06 s) comes first, followed by one dummy TR
without ADC and the 11 TRs of the TSE scan.

![Overview of the whole sequence](doc/tse_overview.png)

### Reference scan

The reference scan of one slice: a 90° excitation, a 100° refocusing pulse whose
echo is not acquired, and 64 refocusing pulses of 20°, each with one line. The
echo spacing is 4.06 ms. The lines are fully sampled, one after the other from
line +7 down to line -56, so the k-space center is the 8th line.

![Reference scan of one slice](doc/tse_reference.png)

### One TR of the TSE scan

The echo trains of the four slices, one every 1.6375 s, TR = 6.55 s.

![RF, gradient and ADC events of one TR](doc/tse_tr.png)

### Readout train

SPAIR, saturation band, excitation, the 13 echoes of the first shot and the
flip-back. Times are relative to the center of the excitation; echo 8, at
55.12 ms, is the one at the effective TE.

![RF, gradient and ADC events of one echo train](doc/tse_readout_train.png)

## Simulation result

`sim_brain_tse.jl` reads `tse.mtrk`, simulates it with KomaMRI on a 3D brain
phantom with an array of 8 receive coils and reconstructs the images with GRAPPA.
The phantom is scaled to 0.6 in plane, to fit the field of view of the knee
protocol.

```bash
julia --project=<KomaInterface.jl> sim_brain_tse.jl     # in mtrk_sequences
```

The script needs the Julia environment of KomaInterface.jl. It saves the images
as NIfTI files next to itself.

![Simulated TSE images of the four slices](doc/tse_sim_result.png)

The four slices of the default protocol.

## Figures

The figures are made by `doc/make_tse_figures.py` from `tse.mtrk` and the image
saved by `sim_brain_tse.jl`:

```bash
python doc/make_tse_figures.py [path/to/tse.nii.gz]
```

Without an argument it reads `tse.nii.gz` in `mtrk_sequences`.
