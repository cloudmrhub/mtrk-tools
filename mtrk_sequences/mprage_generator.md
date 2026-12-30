# mprage_generator.py

Generates a 3D T1-weighted MPRAGE sequence in mtrk: a slab-selective adiabatic
inversion, after which all phase-encoding lines of one partition are read by an
RF-spoiled gradient echo train. The outer loop runs over the partitions.

## Usage

```bash
conda activate mtrk
cd mtrk_sequences
python mprage_generator.py     # writes mprage.mtrk and mprage.seq (Pulseq)
```

```python
from mprage_generator import mprage_generator

sequence = mprage_generator(n_z=8, partition_thickness_mm=1)   # returns a PulseSequence
```

With the default parameters the sequence has 6 encoded partitions of 256 lines,
an echo spacing of 5.75 ms and takes 18 s, including two dummy TRs.

The waveform, RF pulse and file-entry helpers are in `sequence_helpers.py`.

## Input parameters

All parameters are optional. Times are in ?s, lengths in mm, angles in degrees.

### Geometry and sampling

| Parameter                | Default    | Description                                                                      | Constraints |
| ------------------------ | ---------- | -------------------------------------------------------------------------------- | ----------- |
| `n_x`                    | 256        | Pixels along the readout (before oversampling)                                   | Even        |
| `n_y`                    | 256        | Phase-encoding lines, which is also the turbo factor                             | Even        |
| `n_z`                    | 4          | Partitions of the excited slab                                                   |             |
| `fov_mm`                 | [256, 256] | Field of view in plane: one number, or readout and phase encoding                |             |
| `partition_thickness_mm` | 2          | Thickness of a partition; the slab is `n_z` times this                           |             |
| `slice_oversampling`     | 33.3       | Additional partitions in percent, rounded up to whole ones (2 with the defaults) | 0 or more   |
| `readout_os`             | 2          | Readout oversampling factor                                                      |             |
| `bandwidth_per_pixel`    | 260        | Readout bandwidth in Hz per pixel (260.4 obtained)                               |             |

### Contrast and timing

| Parameter                | Default | Description                                                             | Constraints                                              |
| ------------------------ | ------- | ----------------------------------------------------------------------- | -------------------------------------------------------- |
| `te_us`                  | 2400    | Echo time                                                               | At least 1620 ?s with the defaults                       |
| `ti_us`                  | 907000  | From the center of the inversion to the excitation which samples ky = 0 | Multiple of 10 ?s; at least 751310 ?s with the defaults  |
| `tr_us`                  | 2200000 | From one inversion to the next                                          | Multiple of 10 ?s; at least 1647750 ?s with the defaults |
| `flip_exc_deg`           | 9       | Flip angle of the gradient echo train                                   |                                                          |
| `rf_spoil_increment_deg` | 50      | Phase increment of the RF spoiling                                      |                                                          |
| `dummies`                | 2       | TRs without ADC played first                                            | 0 to the number of encoded partitions                    |

The echo spacing is not a parameter: it is the shortest one which fits TE, the
readout and the spoilers.

### RF pulses and spoiling

| Parameter              | Default | Description                                                                            |
| ---------------------- | ------- | -------------------------------------------------------------------------------------- |
| `exc_duration_us`      | 640     | Duration of the SLR excitation pulse                                                   |
| `exc_tbw`              | 6       | Time-bandwidth product of the excitation pulse                                         |
| `inv_duration_us`      | 10240   | Duration of the hyperbolic secant inversion pulse                                      |
| `inv_beta`             | 674.35  | Modulation parameter beta of the inversion pulse in rad/s                              |
| `inv_mu`               | 5.0     | Parameter mu of the inversion pulse                                                    |
| `inv_b1_hz`            | 497.0   | Peak B1 of the inversion pulse in Hz                                                   |
| `inv_thickness_factor` | 2.0     | Inverted slab relative to the excited slab                                             |
| `spoil_cycles`         | 2       | Dephasing in cycles across a partition after every readout, on the read and slice axes |

### Hardware

| Parameter | Default | Description                                                                                                                                                                                                      |
| --------- | ------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `system`  | `None`  | `System` object with the hardware limits. `None` uses `System()`: 45 mT/m, 200 mT/m/ms, RF dead time 100 ?s, RF ringdown 20 ?s, ADC dead time 10 ?s, gradient raster 10 ?s, RF sample spacing 20 ?s, B0 = 2.89 T |

## Sequence features

- **Adiabatic inversion:** slab-selective hyperbolic secant pulse on a slab
  twice as thick as the excited one, followed by a spoiler.
- **Slab-selective excitation** with an SLR pulse.
- **RF spoiling and gradient spoiling** after every readout.
- **Rewound phase and partition encoding.**
- **Asymmetric echo:** as much of the readout before the echo is left out as TE
  requires (with the defaults 84 of 128 pixels are acquired before the echo).
- **Linear phase-encoding order:** ky runs from -128 to 127 in every train, so
  ky = 0 is in the middle of the train, at TI.
- **Slice oversampling:** 6 partitions are encoded, the outer ones are discarded
  in the reconstruction.
- **Dummy TRs** without ADC to approach the steady state.
- **TI and TR as equations** in the mtrk file (`set(TI)`, `set(TR)`).

### Reconstruction

The mdh counters `line` and `partition` hold the phase-encoding indices,
`k = index - n/2`. `infos.slices` and the z value of `infos.fov` describe the
encoded volume, `settings.partitions` holds `n_z`. The missing part of the echo
has to be filled, its size follows from `settings.pre_echo`.
`sim_brain_mprage.jl` zero-fills it and applies a Fermi filter.

## Sequence diagrams

### Whole sequence

Two dummy TRs, then one TR for each of the 6 encoded partitions.

![Overview of the whole sequence](doc/mprage_overview.png)

### One TR

Inversion, wait until TI, the train of 256 gradient echoes and recovery until TR.

![RF, gradient and ADC events of one TR](doc/mprage_tr.png)

### Gradient echoes

Three gradient echoes in the middle of a train.

![RF, gradient and ADC events of three gradient echoes](doc/mprage_echoes.png)

## Simulation result

`sim_brain_mprage.jl` reads `mprage.mtrk`, simulates it with KomaMRI on a 3D
brain phantom with one receive coil and reconstructs the slab.

The images are reconstructed with `reconstruct_with_labels` of KomaMRI, see
`recon_helpers.jl`.

```bash
julia --project=<KomaInterface.jl> sim_brain_mprage.jl     # in mtrk_sequences
```

The script needs the Julia environment of KomaInterface.jl. It saves the images
as NIfTI files next to itself. The phantom has 27 million spins; the simulation
took about 50 minutes on an NVIDIA T1200 laptop GPU.

![Simulated MPRAGE images of the slab](doc/mprage_sim_result.png)

The 4 slices of the default protocol.

## Figures

The figures are made by `doc/make_mprage_figures.py` from `mprage.mtrk` and the
image saved by `sim_brain_mprage.jl`:

```bash
python doc/make_mprage_figures.py [path/to/mprage.nii.gz]
```

Without an argument it reads `mprage.nii.gz` in `mtrk_sequences`.
