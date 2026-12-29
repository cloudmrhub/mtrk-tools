"""
Cartesian spin echo, shared by se2d_generator.py, se2dms_generator.py and
se3d_generator.py: one phase-encoding line per TR.

The echo and repetition times are equations in the mtrk file (set(TE),
set(TR)), so they can be changed there.
"""

from functools import partial
from pathlib import Path

# makes the tools of mtrk_designer_api importable
from sequence_helpers import GAMMA, trapezoid, symmetric_gradient, loop
import sequence_helpers as helpers
from SDL_read_write.pydanticSDLHandler import *
from simpleWaveformGenerator import pulse_designer
from ReadoutBlocks.mtrkReadoutBlockGenerator import dwell_time_us
from mtrkToPulseqConverter import mtrkToPulseqConverter

import json
import math
import jsbeautifier
import re
import numpy as np


def spin_echo(
    n_x, n_y, fov_mm, slice_thickness_mm, te_us, tr_us, flip_exc_deg,
    flip_ref_deg, bandwidth_per_pixel, rf_duration_us, rf_tbw, crusher_cycles,
    readout_os, system,
    n_slices: int = 1,
    n_partitions: int | None = None,
    slab_factor: float = 1.0,
    slice_oversampling: float = 0.0,
    refocus_slab_factor: float = 1.0,
    rf_design: str = "sinc",
    measurement: str = "se_2d",
    description: str = "Spin Echo 2D Sequence",
) -> PulseSequence:
    """
    Generates the spin echo sequence; see the generators for the parameters.

    n_slices > 1 acquires that many contiguous 2D slices, interleaved: each TR
    has one line of every slice, the odd slices first. The lines are the outer
    loop (counter 3), the slices the inner one (counter 2).
    n_partitions makes it 3D: n_partitions * slice_thickness_mm is encoded along
    the slice axis, plus slice_oversampling [%] more. A slab slab_factor times
    the n_partitions is excited, and one refocus_slab_factor times the excited
    one is refocused. The partitions are the outer loop (counter 2), the lines
    the inner one (3). rf_design is "sinc", or "slr" for the SLR design of the
    MPRAGE, with time-bandwidth product rf_tbw.
    """
    system = System() if system is None else system
    grt_us = system.grt_us

    if n_x % 2 or n_y % 2:
        raise ValueError("n_x and n_y have to be even")
    if te_us % (2 * grt_us) or tr_us % grt_us:
        raise ValueError(f"te_us has to be a multiple of {2 * grt_us} us and "
                         f"tr_us of {grt_us} us")
    dt_us = dwell_time_us(bandwidth_per_pixel, n_x, readout_os)

    is3d = n_partitions is not None
    if is3d and n_slices != 1:
        raise ValueError("a 3D sequence has one slab")
    # encoded partitions, with the oversampling, rounded up to an even number
    n_enc = 2 * math.ceil(n_partitions * (1 + slice_oversampling / 100) / 2
                          - 1e-3) if is3d else 1
    n_outer = n_enc if is3d else n_slices
    if n_outer < 1 or (is3d and n_partitions % 2):
        raise ValueError("n_slices >= 1, n_partitions has to be even")
    nested = is3d or n_slices > 1
    line_counter = 3 if nested else 2
    encoded_mm = slice_thickness_mm * n_enc
    excited_mm = round(slice_thickness_mm
                       * (n_partitions * slab_factor if is3d else 1), 2)
    refocus_mm = round(excited_mm * (refocus_slab_factor if is3d else 1), 2)
    # the slices share the TR, in equal parts on the gradient raster
    shots = 1 if is3d else n_slices
    shot_us = tr_us // (shots * grt_us) * grt_us

    sequence_data = PulseSequence()
    sequence_data.file = File(format="Custom!", version=1,
                              measurement=measurement, system="Skyra-XQ")
    sequence_data.system = system
    add_array = partial(helpers.add_array, sequence_data)
    add_rf = partial(helpers.add_rf, sequence_data)
    add_equation = partial(helpers.add_equation, sequence_data)

    def add_grad(name, waveform, amplitude):
        add_array(name, waveform)
        sequence_data.objects[name] = GradientObject(
            array=name, duration=len(waveform) * grt_us, tail=0,
            amplitude=float(amplitude))
        return len(waveform) * grt_us

    def whole(value):
        return int(value) if float(value).is_integer() else value

    # ==========================================================================
    # RF pulses and slice selection
    # ==========================================================================
    margin_us = max(system.rf_dead_time_us, system.rf_ringdown_time_us)
    slice_amp = rf_tbw / (rf_duration_us * 1e-6) \
                / (GAMMA * excited_mm * 1e-3) * 1e3   # mT/m
    slice_wf, _ = symmetric_gradient(slice_amp, rf_duration_us, margin_us,
                                     system)
    slice_len = add_grad("grad_slice", slice_wf, slice_amp)
    rf_start = slice_len // 2 - rf_duration_us // 2  # centered on the gradient
    rf_center = rf_start + rf_duration_us // 2

    samples, _ = helpers.rf_samples(rf_duration_us, system.rf_dt_us)
    if rf_design == "slr":
        magnitude, phase = pulse_designer(
            "slr", [rf_tbw, samples, 0.01, 0.01, "st", "ls"])
    else:
        magnitude, phase = pulse_designer("sinc", [samples, 1])
    # slices lie side by side around the isocenter, from low to high z
    freq_offset = None
    if n_slices > 1:
        hz_per_slice = GAMMA * slice_amp * 1e-3 * slice_thickness_mm * 1e-3
        # counter 2 counts the excitations of a TR: slices 0, 2, 4, ... first,
        # then 1, 3, 5, ...
        half = (n_slices + 1) // 2
        slice_index = f"(2*ctr(2)-int(ctr(2)/{half})*{2 * half - 1})"
        freq_offset = add_equation(
            "equation_freq_offset",
            f"int({hz_per_slice}*({slice_index}-{(n_slices - 1) / 2}))")
    for name, flip, purpose, thickness in (
            ("rf_excitation", flip_exc_deg, "excitation", excited_mm),
            ("rf_refocusing", flip_ref_deg, "refocusing", refocus_mm)):
        add_rf(name, magnitude, phase, rf_duration_us, flip, purpose,
               whole(thickness), freq_offset=freq_offset)

    # a wider refocused slab needs a weaker gradient, with the same center
    refocus_grad, refocus_len = "grad_slice", slice_len
    if refocus_mm != excited_mm:
        ref_amp = slice_amp * excited_mm / refocus_mm
        ref_wf, _ = symmetric_gradient(ref_amp, rf_duration_us, margin_us,
                                       system)
        refocus_grad = "grad_slice_refocus"
        refocus_len = add_grad(refocus_grad, ref_wf, ref_amp)
    refocus_shift = (slice_len - refocus_len) // 2

    # half of the slice gradient is rephased after the excitation
    rephase_wf, rephase_amp = trapezoid(
        -slice_amp * float(np.sum(slice_wf)) * grt_us / 2, system)
    rephase_len = add_grad("grad_slice_rephase", rephase_wf, rephase_amp)

    # ==========================================================================
    # Crushers, readout and phase encoding
    # ==========================================================================
    crush_wf, crush_amp = trapezoid(
        crusher_cycles * 1e9 / (GAMMA * slice_thickness_mm * 1e-3), system)
    crush_len = add_grad("grad_crush", crush_wf, crush_amp)

    read_amp = 1 / (GAMMA * fov_mm * 1e-3 * dt_us * 1e-6) * 1e3
    ramp_pts = max(1, int(np.ceil(read_amp / system.slew_mTm_ms * 1e3 / grt_us)))
    adc_len = int(round(n_x * dt_us))
    # ADC centered on the echo, on the gradient raster
    adc_before_echo = helpers.to_grid(adc_len / 2, grt_us)
    flat_pts = helpers.to_grid((ramp_pts + 1) * grt_us + adc_len, grt_us) \
               // grt_us - ramp_pts
    read_wf = np.concatenate((np.linspace(0, 1, ramp_pts + 1), np.ones(flat_pts),
                              np.linspace(1, 0, ramp_pts + 1)))
    read_len = add_grad("grad_read", read_wf, read_amp)
    read_before_echo = adc_before_echo + (ramp_pts + 1) * grt_us

    # area of the readout gradient up to the center of the ADC
    echo_in_read = read_before_echo - adc_before_echo + adc_len / 2
    prephase_wf, prephase_amp = trapezoid(
        -read_amp * (echo_in_read - (ramp_pts + 1) * grt_us / 2), system)
    prephase_len = add_grad("grad_read_prephase", prephase_wf, prephase_amp)

    line_area = 1e9 / (GAMMA * fov_mm * 1e-3)  # mT/m*us per line
    phase_wf, phase_amp = trapezoid(n_y // 2 * line_area, system)
    phase_len = add_grad("grad_phase", phase_wf, phase_amp)
    step_amp = float(phase_amp) / (n_y // 2)   # mT/m per line

    partition_len = 0
    if is3d:
        part_area = 1e9 / (GAMMA * encoded_mm * 1e-3)  # mT/m*us per partition
        part_wf, part_amp = trapezoid(n_enc // 2 * part_area, system)
        partition_len = add_grad("grad_partition", part_wf, part_amp)
        part_step = float(part_amp) / (n_enc // 2)  # mT/m per partition

    sequence_data.objects["adc"] = AdcReadout(
        duration=adc_len, samples=n_x, dwelltime=int(round(dt_us * 1000)))
    sequence_data.objects["ttl"] = Ttl(duration=grt_us, event="osc0")

    # ==========================================================================
    # Timing
    # ==========================================================================
    encode_len = max(prephase_len, phase_len, partition_len)
    # the refocusing pulse starts rf_start after TE/2, the echo is at
    # rf_center + TE
    min_half_te = max(
        slice_len + rephase_len + crush_len - refocus_shift,
        refocus_len + refocus_shift + crush_len + encode_len
        + read_before_echo - rf_center)
    if te_us // 2 < min_half_te:
        raise ValueError(f"te_us = {te_us} is too short, "
                         f"at least {2 * min_half_te} us")
    read_end = rf_center - read_before_echo + read_len  # after TE
    # in 3D the spoiler follows the partition rewinder on the same axis, and also
    # waits for the phase rewinder: read_seq_mtrk of KomaInterface.jl cannot cut
    # a block at its start while a gradient is running on another axis
    spoil_delay = max(partition_len, phase_len) if is3d else 0
    min_tr = te_us + read_end + max(phase_len, spoil_delay + crush_len)
    if shot_us < min_tr:
        raise ValueError(f"tr_us = {tr_us} is too short, at least "
                         f"{shots * min_tr} us")

    def at_half_te(name, offset):
        return add_equation(f"equation_{name}", f"set(TE)/2+({offset})")

    def at_te(name, offset):
        return add_equation(f"equation_{name}", f"set(TE)+({offset})")

    crush1_time = at_half_te("crusher_1", refocus_shift - crush_len)
    refocus_time = at_half_te("refocus_gradient", refocus_shift)
    rf_refocus_time = at_half_te("rf_refocusing", rf_start)
    crush2_time = at_half_te("crusher_2", refocus_shift + refocus_len)
    encode_time = at_te("encoding", rf_center - read_before_echo - encode_len)
    read_time = at_te("readout", rf_center - read_before_echo)
    adc_time = at_te("adc", rf_center - adc_before_echo)
    end_time = at_te("readout_end", read_end)
    spoil_time = at_te("spoiler", read_end + spoil_delay) if is3d else end_time
    tr_time = add_equation(
        "equation_tr", "set(TR)" if shots == 1
        else f"int(set(TR)/{shots * grt_us})*{grt_us}")

    # ==========================================================================
    # Events of one TR
    # ==========================================================================
    def grad_step(axis, name, time):
        return Grad(axis=axis, object=name, time=time)

    def rf_step(name, time):
        return Rf(object=name, time=time,
                  added_phase=AddedPhase(type="float", float=0))

    def encoding_step(axis, gradient, name, time, amp_step, counter, count):
        text = f"{amp_step}*(ctr({counter})-{count // 2})"
        return GradWithAmplitude(
            axis=axis, object=gradient, time=time,
            amplitude=add_equation(f"equation_{name}", text))

    def phase_step(name, time, sign):
        return encoding_step("phase", "grad_phase", name, time,
                             sign * step_amp, line_counter, n_y)

    def partition_steps(name, time, sign):
        if not is3d:
            return []
        return [encoding_step("slice", "grad_partition", name, time,
                              sign * part_step, 2, n_enc)]

    steps = [
        Init(gradients="logical"),
        Sync(object="ttl", time=0),
        # excitation
        grad_step("slice", "grad_slice", 0),
        rf_step("rf_excitation", rf_start),
        grad_step("slice", "grad_slice_rephase", slice_len),
        # refocusing between crushers
        *[grad_step(axis, "grad_crush", crush1_time)
          for axis in ("slice", "phase", "read")],
        grad_step("slice", refocus_grad, refocus_time),
        rf_step("rf_refocusing", rf_refocus_time),
        *[grad_step(axis, "grad_crush", crush2_time)
          for axis in ("slice", "phase", "read")],
        # encoding and readout
        grad_step("read", "grad_read_prephase", encode_time),
        phase_step("phase_encode", encode_time, 1),
        *partition_steps("partition_encode", encode_time, 1),
        grad_step("read", "grad_read", read_time),
        Adc(object="adc", time=adc_time, frequency=0, phase=0,
            added_phase=AddedPhase(type="float", float=0),
            mdh={"line": MdhOption(type="counter", counter=line_counter),
                 **({"partition": MdhOption(type="counter", counter=2)}
                    if is3d else {}),
                 "first_scan_slice": MdhOption(type="counter",
                                               counter=line_counter, target=0),
                 "last_scan_slice": MdhOption(type="counter",
                                              counter=line_counter,
                                              target=n_y - 1)}),
        # rewinder and spoiler
        phase_step("phase_rewind", end_time, -1),
        *partition_steps("partition_rewind", end_time, -1),
        grad_step("slice", "grad_crush", spoil_time),
        Mark(time=tr_time),
        Submit()]

    def block(name, message, steps):
        sequence_data.instructions[name] = Instruction(
            print_counter="on", print_message=message, steps=steps)

    if is3d:
        block("main", "Looping over partitions",
              [loop(2, n_enc, "block_lines")])
        block("block_lines", "Looping over lines", [loop(3, n_y, "block_TR")])
    elif nested:
        block("main", "Looping over lines", [loop(3, n_y, "block_slices")])
        block("block_slices", "Looping over slices",
              [loop(2, n_slices, "block_TR")])
    else:
        block("main", "Looping over lines", [loop(2, n_y, "block_TR")])
    sequence_data.instructions["block_TR"] = Instruction(
        print_counter="on", print_message="Spin echo", steps=steps)

    # ==========================================================================
    # Settings and sequence information
    # ==========================================================================
    sequence_data.settings = Settings(
        readout_os=readout_os, TE=te_us, TR=tr_us, base_resolution=n_x,
        **({"partitions": n_partitions} if is3d else {}))
    sequence_data.infos = Info(
        description=description,
        slices=n_outer,
        fov=whole(fov_mm),
        dz=whole(slice_thickness_mm),
        is3D=is3d,
        pelines=n_y,
        seqstring="YARRA",
        reconstruction="%SiemensIceProgs%\\IceProgram" + ("3D" if is3d else "2D"))

    scan_s = int(round((n_outer if is3d else 1) * n_y * tr_us * 1e-6))
    matrix = f"{n_x} x {n_y}" + (f" x {n_outer}" if nested else "")
    print(f"{description}: {matrix}, slice {slice_thickness_mm} mm, bandwidth "
          f"{1e6 / (n_x * dt_us):.1f} Hz/px, scan time "
          f"{scan_s // 60}:{scan_s % 60:02d} min")

    return sequence_data


def write(sequence_data, script, name):
    """Writes name.mtrk and name.seq (Pulseq) next to the script."""
    folder = Path(script).resolve().parent
    mtrk_file, seq_file = str(folder / f"{name}.mtrk"), str(folder / f"{name}.seq")
    with open(mtrk_file, "w") as sdlFileOut:
        options = jsbeautifier.default_options()
        options.indent_size = 4
        data_to_print = jsbeautifier.beautify(
            json.dumps(sequence_data.model_dump(mode="json")), options)
        sdlFileOut.write(re.sub(r'}, {', '},\n            {', data_to_print))
    mtrkToPulseqConverter(mtrk_file, seq_file, plot=False)
