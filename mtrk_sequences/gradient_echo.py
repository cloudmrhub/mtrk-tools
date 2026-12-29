"""
Spoiled Cartesian gradient echo (FLASH), shared by gre2d_generator.py and
gre3d_generator.py: excitation, encoding, readout, then rewinders and spoilers,
with RF spoiling.
"""

import math

import numpy as np

from sequence_helpers import GAMMA, trapezoid, symmetric_gradient, loop
import sequence_helpers as helpers
from SDL_read_write.pydanticSDLHandler import *
from simpleWaveformGenerator import pulse_designer
from ReadoutBlocks.mtrkReadoutBlockGenerator import dwell_time_us


def gradient_echo(
    n_x: int, n_y: int, fov_mm: float, thickness_mm: float, te_us: int,
    tr_us: int, flip_deg: float, bandwidth_per_pixel: float,
    rf_duration_us: int, rf_tbw: float,
    read_spoil_cycles: float, slice_spoil_cycles: float,
    rf_spoil_increment_deg: float, dummies: int, readout_os: int,
    system: System | None,
    n_partitions: int | None = None,
    slice_oversampling: float = 0.0,
    phase_spoil_cycles: float = 0.0,
) -> PulseSequence:
    """
    One 2D slice of thickness_mm, or with n_partitions a 3D slab of n_partitions
    partitions of that thickness, plus slice_oversampling [%] encoded partitions.
    The pulse is a sinc in 2D and the SLR design of the MPRAGE in 3D. In 3D the
    partitions are the outer loop (counter 2) and the lines the inner one (3).
    read_spoil_cycles is the dephasing of the read spoiler across a pixel,
    slice_spoil_cycles that of the slice spoiler across a slice or partition.
    phase_spoil_cycles > 0 adds a spoiler of that many cycles across a pixel on
    the phase axis, combined with the phase rewinder.
    Times are in us, lengths in mm.
    """
    system = System() if system is None else system
    grt_us = system.grt_us
    is3d = n_partitions is not None

    if n_x % 2 or n_y % 2 or (is3d and n_partitions % 2):
        raise ValueError("n_x, n_y and n_partitions have to be even")
    if te_us % grt_us or tr_us % grt_us:
        raise ValueError(f"te_us and tr_us have to be multiples of {grt_us} us")
    if dummies < 0:
        raise ValueError("dummies cannot be negative")
    n_enc = 2 * math.ceil(n_partitions * (1 + slice_oversampling / 100) / 2
                          - 1e-3) if is3d else 1
    excited_mm = thickness_mm * (n_partitions if is3d else 1)
    dt_us = dwell_time_us(bandwidth_per_pixel, n_x, readout_os)

    sequence_data = PulseSequence()
    sequence_data.file = File(format="Custom!", version=1,
                              measurement="gre_3d" if is3d else "gre_2d",
                              system="Skyra-XQ")
    sequence_data.system = system

    def add_grad(name, waveform, amplitude):
        helpers.add_array(sequence_data, name, waveform)
        sequence_data.objects[name] = GradientObject(
            array=name, duration=len(waveform) * grt_us, tail=0,
            amplitude=float(amplitude))
        return len(waveform) * grt_us

    def add_equation(name, text):
        return helpers.add_equation(sequence_data, name, text)

    def whole(value):
        return int(value) if float(value).is_integer() else value

    # ==========================================================================
    # Excitation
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
    if is3d:
        pulse = pulse_designer("slr", [rf_tbw, samples, 0.01, 0.01, "st", "ls"])
    else:
        pulse = pulse_designer("sinc", [samples, 1])
    helpers.add_rf(sequence_data, "rf_excitation", *pulse, rf_duration_us,
                   flip_deg, "excitation", whole(excited_mm))

    # ==========================================================================
    # Encoding, readout and spoiling
    # ==========================================================================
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

    # the read spoiler dephases across a pixel, the slice spoiler across a slice
    # or partition
    read_spoil_area = read_spoil_cycles * 1e9 / (GAMMA * fov_mm / n_x * 1e-3)
    slice_spoil_area = slice_spoil_cycles * 1e9 / (GAMMA * thickness_mm * 1e-3)
    spoil_wf, spoil_amp = trapezoid(read_spoil_area, system)
    spoil_len = add_grad("grad_spoil_read", spoil_wf, spoil_amp)

    # on the slice axis the rephaser and the spoiler, in 3D combined with the
    # partition encoding: one shape each, with the amplitude for the area
    reph_area = -slice_amp * float(np.sum(slice_wf)) * grt_us / 2
    part_area = 1e9 / (GAMMA * thickness_mm * n_enc * 1e-3) if is3d else 0

    def slice_gradient(name, area, part_sign):
        largest = abs(area) + n_enc // 2 * part_area if is3d else abs(area)
        waveform, amplitude = trapezoid(largest, system)
        unit = largest / amplitude                  # area at 1 mT/m
        length = add_grad(name, waveform, area / unit)
        if not is3d:
            return length, None
        return length, add_equation(
            f"equation_{name[5:]}",
            f"{area / unit}+{part_sign * part_area / unit}*(ctr(2)-{n_enc // 2})")

    pre_len, pre_slice = slice_gradient("grad_pre_slice", reph_area, 1)
    post_len, post_slice = slice_gradient("grad_post_slice", slice_spoil_area, -1)

    # an optional phase spoiler is one gradient with the rewinder. The object has
    # the amplitude of the spoiler alone, for the dummy TRs
    phase_post_len, post_phase = phase_len, None
    if phase_spoil_cycles:
        area = phase_spoil_cycles * 1e9 / (GAMMA * fov_mm / n_y * 1e-3)
        largest = n_y // 2 * line_area + abs(area)
        waveform, amplitude = trapezoid(largest, system)
        unit = largest / amplitude                  # area at 1 mT/m
        phase_post_len = add_grad("grad_post_phase", waveform, area / unit)
        post_phase = add_equation(
            "equation_post_phase",
            f"{area / unit}+{-line_area / unit}"
            f"*(ctr({3 if is3d else 2})-{n_y // 2})")

    sequence_data.objects["adc"] = AdcReadout(
        duration=adc_len, samples=n_x, dwelltime=int(round(dt_us * 1000)))
    sequence_data.objects["ttl"] = Ttl(duration=grt_us, event="osc0")

    # ==========================================================================
    # Timing: TE from the center of the pulse to the center of the ADC
    # ==========================================================================
    encode_len = max(prephase_len, phase_len, pre_len)
    min_te = slice_len - rf_center + encode_len + read_before_echo
    if te_us < min_te:
        raise ValueError(f"te_us = {te_us} is too short, at least {min_te} us")
    read_end = rf_center - read_before_echo + read_len  # after TE
    min_tr = te_us + read_end + max(phase_post_len, spoil_len, post_len)
    if tr_us < min_tr:
        raise ValueError(f"tr_us = {tr_us} is too short, at least {min_tr} us")

    def at_te(name, offset):
        return add_equation(f"equation_{name}", f"set(TE)+({offset})")

    encode_time = at_te("encoding", rf_center - read_before_echo - encode_len)
    read_time = at_te("readout", rf_center - read_before_echo)
    adc_time = at_te("adc", rf_center - adc_before_echo)
    end_time = at_te("readout_end", read_end)
    tr_time = add_equation("equation_tr", "set(TR)")

    # ==========================================================================
    # Events of one TR
    # ==========================================================================
    line_counter = 3 if is3d else 2

    def grad_step(axis, name, time, amplitude=None):
        if amplitude is None:
            return Grad(axis=axis, object=name, time=time)
        return GradWithAmplitude(axis=axis, object=name, time=time,
                                 amplitude=amplitude)

    def phase_step(name, time, sign):
        text = f"{sign * step_amp}*(ctr({line_counter})-{n_y // 2})"
        return grad_step("phase", "grad_phase", time,
                         add_equation(f"equation_{name}", text))

    steps = [
        Calc(type="float_rfspoil", float=0, increment=rf_spoil_increment_deg),
        Init(gradients="logical"),
        Sync(object="ttl", time=0),
        grad_step("slice", "grad_slice", 0),
        Rf(object="rf_excitation", time=rf_start,
           added_phase=AddedPhase(type="float", float=0)),
        grad_step("slice", "grad_pre_slice", encode_time, pre_slice),
        phase_step("phase_encode", encode_time, 1),
        grad_step("read", "grad_read_prephase", encode_time),
        grad_step("read", "grad_read", read_time),
        Adc(object="adc", time=adc_time, frequency=0, phase=0,
            added_phase=AddedPhase(type="float", float=0),
            mdh={"line": MdhOption(type="counter", counter=line_counter),
                 "partition": MdhOption(type="counter", counter=2)} if is3d
                else {"line": MdhOption(type="counter", counter=line_counter)}),
        grad_step("phase", "grad_post_phase", end_time, post_phase)
        if phase_spoil_cycles else phase_step("phase_rewind", end_time, -1),
        grad_step("slice", "grad_post_slice", end_time, post_slice),
        grad_step("read", "grad_spoil_read", end_time),
        Mark(time=tr_time),
        Submit()]

    def block(name, message, steps, printing="on"):
        sequence_data.instructions[name] = Instruction(
            print_counter=printing, print_message=message, steps=steps)

    # the dummy TRs run before the loops over the encoding counters
    main = [loop(2, n_enc, "block_lines") if is3d else loop(2, n_y, "block_TR")]
    if dummies:
        main.insert(0, loop(4, dummies, "block_TR_dummy"))
    block("main", "Running main loop", main)
    if is3d:
        block("block_lines", "Looping over lines", [loop(3, n_y, "block_TR")])
    block("block_TR", "Gradient echo", steps)
    if dummies:
        # no ADC and no encoding; without an equation the gradients have the
        # amplitude of their object, the rephaser or the spoiler alone
        dummy_steps = [
            grad_step(step.axis, step.object, step.time)
            if step.action == "grad" and step.axis != "read" else step
            for step in steps
            if step.action != "adc"
            and getattr(step, "object", None) != "grad_phase"]
        block("block_TR_dummy", "Dummy TR", dummy_steps, "off")

    # ==========================================================================
    # Settings and sequence information
    # ==========================================================================
    sequence_data.settings = Settings(
        readout_os=readout_os, TE=te_us, TR=tr_us, base_resolution=n_x,
        **({"partitions": n_partitions} if is3d else {}))
    description = f"Gradient Echo {'3D' if is3d else '2D'} Sequence"
    sequence_data.infos = Info(
        description=description,
        slices=n_enc,
        fov=whole(fov_mm),
        dz=whole(thickness_mm),
        is3D=is3d,
        pelines=n_y,
        seqstring="YARRA",
        reconstruction="%SiemensIceProgs%\\IceProgram" + ("3D" if is3d else "2D"))

    scan_s = (n_y * n_enc + dummies) * tr_us * 1e-6
    matrix = f"{n_x} x {n_y}" + (f" x {n_enc}" if is3d else "")
    print(f"{description}: {matrix}, TE {te_us / 1000} ms, TR {tr_us / 1000} ms, "
          f"bandwidth {1e6 / (n_x * dt_us):.1f} Hz/px, scan time {scan_s:.0f} s")

    return sequence_data
