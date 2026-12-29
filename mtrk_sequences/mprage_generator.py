################################################################################
### mtrk project - SDL file generator designing a 3D T1 MPRAGE sequence      ###
### Version 0.2.0                                                            ###
################################################################################
"""
3D T1-weighted MPRAGE: a slab-selective adiabatic inversion, after which all
phase-encoding lines of one partition are read by an RF-spoiled gradient echo
train (turbo factor = n_y). The outer loop runs over the partitions.

The echo is asymmetric: as much of the readout before the echo is left out as
TE requires. The reconstruction has to fill it (settings.pre_echo).
"""

from functools import partial
from pathlib import Path

# makes the tools of mtrk_designer_api importable
from sequence_helpers import GAMMA, trapezoid, lobe, symmetric_gradient, rf_step
import sequence_helpers as helpers
from SDL_read_write.pydanticSDLHandler import *
from simpleWaveformGenerator import pulse_designer
from ReadoutBlocks.mtrkReadoutBlockGenerator import dwell_time_us
from mtrkToPulseqConverter import mtrkToPulseqConverter

import json
import jsbeautifier
import re
import numpy as np

# ==============================================================================
# Sequence generator
# ==============================================================================
def mprage_generator(
    n_x: int = 256,
    n_y: int = 256,
    n_z: int = 4,
    fov_mm: float | tuple[float, float] = [256,256],
    partition_thickness_mm: float = 2,
    slice_oversampling: float = 33.3,
    te_us: int = 2400,
    ti_us: int = 907000,
    tr_us: int = 2200000,
    flip_exc_deg: int = 9,
    bandwidth_per_pixel: float = 260,
    exc_duration_us: int = 640,
    exc_tbw: float = 6,
    inv_duration_us: int = 10240,
    inv_beta: float = 674.35,
    inv_mu: float = 5.0,
    inv_b1_hz: float = 497.0,
    inv_thickness_factor: float = 2.0,
    spoil_cycles: float = 2,
    rf_spoil_increment_deg: int = 50,
    dummies: int = 2,
    readout_os: int = 2,
    system: System | None = None,
) -> PulseSequence:
    """
    Generates the 3D MPRAGE sequence.

    n_z partitions of partition_thickness_mm make up the excited slab (there is
    one slab, so there is no distance factor). slice_oversampling [%] adds
    partitions, rounded up to whole ones, to the encoded volume; they have to be
    discarded in the reconstruction. infos.slices and the z value of infos.fov
    describe the encoded volume, settings.partitions holds n_z.

    ti_us is measured from the center of the inversion pulse to the excitation
    which samples ky = 0, tr_us from one inversion to the next. The echo spacing
    is the shortest one which fits TE, the readout and the spoilers.

    The inversion is the hyperbolic secant of flair_generator, selecting
    inv_thickness_factor times the excited slab. spoil_cycles is the dephasing
    in cycles across a partition thickness, on the read and slice axes, after
    every readout. dummies is the number of TR periods without ADC played first.

    The mdh counters "line" and "partition" hold the phase-encoding indices,
    k = index - n//2.

    Returns:
        PulseSequence: The created sequence data object.
    """
    # ==========================================================================
    # Parameter checks and derived values
    # ==========================================================================
    system = System() if system is None else system
    grt_us = system.grt_us

    # the shared helpers, for this hardware
    loop = helpers.loop
    to_grid = partial(helpers.to_grid, grt_us=grt_us)
    rf_samples = partial(helpers.rf_samples, rf_dt_us=system.rf_dt_us)
    hypsec_pulse = partial(helpers.hypsec_pulse, rf_dt_us=system.rf_dt_us)

    for name, value in (("ti_us", ti_us), ("tr_us", tr_us)):
        if value % grt_us != 0:
            raise ValueError(f"{name} has to be a multiple of {grt_us} us, got {value}")
    if slice_oversampling < 0:
        raise ValueError("slice_oversampling cannot be negative")
    if n_x % 2 or n_y % 2 or dummies < 0:
        raise ValueError("n_x and n_y have to be even, dummies >= 0")
    n_z_enc = int(np.ceil(n_z * (1 + slice_oversampling / 100) - 1e-9))
    if dummies > n_z_enc:
        raise ValueError(f"dummies cannot be more than {n_z_enc}")
    fov_x, fov_y = (fov_mm, fov_mm) if isinstance(fov_mm, (int, float)) else fov_mm
    slab_mm = n_z * partition_thickness_mm
    fov_z = n_z_enc * partition_thickness_mm  # encoded
    dt_us = dwell_time_us(bandwidth_per_pixel, n_x, readout_os)

    sequence_data = PulseSequence()
    sequence_data.file = File(format="Custom!", version=1,
                              measurement="mprage_3d", system="Skyra-XQ")
    sequence_data.system = system
    add_array = partial(helpers.add_array, sequence_data)
    add_rf = partial(helpers.add_rf, sequence_data)
    add_equation = partial(helpers.add_equation, sequence_data)

    # ==========================================================================
    # Helpers: arrays, gradients, RF pulses, equations and steps
    # ==========================================================================
    def add_grad(name, waveform, amplitude):
        add_array(name, waveform)
        sequence_data.objects[name] = GradientObject(
            array=name, duration=len(waveform) * grt_us, tail=0,
            amplitude=float(amplitude))
        return len(waveform) * grt_us

    def moment(waveform, amplitude, until_us=None):
        """
        Area [mT/m*us] of a gradient from its start to until_us (to its end if
        None); value i is played at (i + 1/2) raster times.
        """
        times = np.concatenate(([0], (np.arange(len(waveform)) + 0.5) * grt_us,
                                [len(waveform) * grt_us]))
        values = np.concatenate(([0], waveform, [0]))
        fine = np.arange(0, (times[-1] if until_us is None else until_us) + 0.5)
        played = np.interp(fine, times, values)
        return amplitude * float(np.sum((played[1:] + played[:-1]) / 2))

    def grad_step(axis, name, time):
        return Grad(axis=axis, object=name, time=int(time))

    def whole(value):
        return int(value) if float(value).is_integer() else value

    # ==========================================================================
    # RF pulses and slab-selection gradients
    # ==========================================================================
    margin_us = max(system.rf_dead_time_us, system.rf_ringdown_time_us)

    def slab_selection(name, bandwidth_hz, duration_us, thickness_mm):
        amp = bandwidth_hz / (GAMMA * thickness_mm * 1e-3) * 1e3
        waveform, _ = symmetric_gradient(amp, duration_us, margin_us, system)
        length = add_grad(name, waveform, amp)
        rf_start = length // 2 - duration_us // 2  # centered on the gradient
        return amp, waveform, rf_start, length

    ## Excitation
    exc_amp, exc_wf, exc_rf_start, exc_len = slab_selection(
        "grad_slab_exc", exc_tbw / (exc_duration_us * 1e-6), exc_duration_us,
        slab_mm)
    samples, _ = rf_samples(exc_duration_us)
    add_rf("rf_excitation",
           *pulse_designer("slr", [exc_tbw, samples, 0.01, 0.01, "st", "ls"]),
           exc_duration_us, flip_exc_deg, "excitation", whole(slab_mm))
    exc_center = exc_rf_start + exc_duration_us // 2

    ## Adiabatic inversion. The "flip angle" makes the converters scale the
    ## pulse to the peak B1; it is not the rotation of the magnetization
    inv_thickness = round(inv_thickness_factor * slab_mm, 2)
    _, _, inv_rf_start, inv_len = slab_selection(
        "grad_slab_inv", inv_mu * inv_beta / np.pi, inv_duration_us,
        inv_thickness)
    magnitude, phase, inv_flip = hypsec_pulse(inv_duration_us, inv_beta,
                                              inv_mu, inv_b1_hz)
    add_rf("rf_inversion", magnitude, phase, inv_duration_us, inv_flip,
           "preparation", whole(inv_thickness))
    inv_center = inv_rf_start + inv_duration_us // 2
    add_grad("grad_spoil_inv", lobe(800, 9000, 600, system), 8.0)

    # ==========================================================================
    # Encoding and readout of one gradient echo
    # ==========================================================================
    ## Phase encoding and rephasing, at the same time on three axes
    line_area = 1e9 / (GAMMA * fov_y * 1e-3)       # mT/m*us per line
    part_area = 1e9 / (GAMMA * fov_z * 1e-3)
    reph_area = moment(exc_wf, exc_amp) - moment(exc_wf, exc_amp, exc_center)
    spoil_area = spoil_cycles * 1e9 / (GAMMA * partition_thickness_mm * 1e-3)

    def shape_for(largest_area):
        """Shortest trapezoid for the area; returns waveform and area at 1 mT/m."""
        waveform, amplitude = trapezoid(largest_area, system)
        return waveform, moment(waveform, 1)

    pre_slice_wf, pre_slice_unit = shape_for(reph_area + n_z_enc // 2 * part_area)
    pre_phase_wf, pre_phase_unit = shape_for(n_y // 2 * line_area)
    post_slice_wf, post_slice_unit = shape_for(spoil_area + n_z_enc // 2 * part_area)
    enc_len = max(len(pre_slice_wf), len(pre_phase_wf)) * grt_us

    ## Readout: asymmetric echo, as many pixels before it as TE allows
    read_amp = 1 / (GAMMA * fov_x * 1e-3 * dt_us * 1e-6) * 1e3
    ramp_pts = max(1, int(np.ceil(read_amp / system.slew_mTm_ms * 1e3 / grt_us)))
    read_start = exc_len + enc_len
    flat_start = read_start + (ramp_pts + 1) * grt_us
    echo = exc_center + te_us
    pre_echo = min(n_x // 2, int((echo - flat_start) / dt_us))
    if pre_echo < n_x // 8:
        raise ValueError(f"TE = {te_us} us is too short, at least "
                         f"{int(flat_start + n_x // 8 * dt_us - exc_center)} us")
    n_acq = pre_echo + n_x // 2  # acquired pixels
    adc_start = int(round(echo - pre_echo * dt_us))
    adc_end = adc_start + n_acq * dt_us
    flat_pts = to_grid(adc_end - read_start) // grt_us - ramp_pts
    read_wf = np.concatenate((np.linspace(0, 1, ramp_pts + 1), np.ones(flat_pts),
                              np.linspace(1, 0, ramp_pts + 1)))
    read_len = add_grad("grad_read", read_wf, read_amp)
    pre_read_wf, pre_read_amp = trapezoid(
        -moment(read_wf, read_amp, echo - read_start), system)
    add_grad("grad_read_prephase", pre_read_wf, pre_read_amp)
    if len(pre_read_wf) * grt_us > enc_len:
        raise ValueError(f"TE = {te_us} us leaves no time for the prephaser")
    sequence_data.objects["adc"] = AdcReadout(
        duration=int(round(n_acq * dt_us)), samples=n_acq,
        dwelltime=int(round(dt_us * 1000)))

    spoil_wf, spoil_amp = trapezoid(spoil_area, system)
    add_grad("grad_spoil_read", spoil_wf, spoil_amp)

    ## Amplitudes [mT/m] of the encoding gradients, k = counter - n//2
    ky = f"(ctr(2)-{n_y // 2})"
    kz = f"(ctr(3)-{n_z_enc // 2})"
    for name, waveform in (("grad_pre_slice", pre_slice_wf),
                           ("grad_pre_phase", pre_phase_wf),
                           ("grad_post_phase", pre_phase_wf),
                           ("grad_post_slice", post_slice_wf)):
        add_grad(name, waveform, 1.0)  # amplitude set by the equations

    def encoded(axis, name, time, text):
        return GradWithAmplitude(
            axis=axis, object=name, time=int(time),
            amplitude=add_equation(f"equation_{name[5:]}", text))

    post_start = read_start + read_len
    post_len = max(len(spoil_wf), len(post_slice_wf), len(pre_phase_wf)) * grt_us
    esp = post_start + post_len  # echo spacing
    pre_start = exc_len

    gre_steps = [
        Calc(type="float_rfspoil", float=0, increment=rf_spoil_increment_deg),
        Init(gradients="logical"),
        grad_step("slice", "grad_slab_exc", 0),
        rf_step("rf_excitation", exc_rf_start),
        encoded("slice", "grad_pre_slice", pre_start,
                f"({-reph_area}+{part_area}*{kz})/{pre_slice_unit}"),
        encoded("phase", "grad_pre_phase", pre_start,
                f"{line_area / pre_phase_unit}*{ky}"),
        grad_step("read", "grad_read_prephase", pre_start),
        grad_step("read", "grad_read", read_start),
        Adc(object="adc", time=adc_start, frequency=0, phase=0,
            added_phase=AddedPhase(type="float", float=0),
            mdh={"line": MdhOption(type="counter", counter=2),
                 "partition": MdhOption(type="counter", counter=3)}),
        encoded("phase", "grad_post_phase", post_start,
                f"{-line_area / pre_phase_unit}*{ky}"),
        encoded("slice", "grad_post_slice", post_start,
                f"({spoil_area}-{part_area}*{kz})/{post_slice_unit}"),
        grad_step("read", "grad_spoil_read", post_start),
        Mark(time=int(esp)),
        Submit()]

    # the amplitudes of the encoding gradients stay within the limits
    peaks = (abs(reph_area + n_z_enc // 2 * part_area) / pre_slice_unit,
             n_y // 2 * line_area / pre_phase_unit,
             (spoil_area + n_z_enc // 2 * part_area) / post_slice_unit)
    if max(peaks) > system.gmax_mTm * 1.001:
        raise ValueError(f"the encoding needs {max(peaks):.1f} mT/m")

    # ==========================================================================
    # TI and TR delays
    # ==========================================================================
    sequence_data.objects["ttl"] = Ttl(duration=grt_us, event="osc0")
    spoil_start = inv_len + grt_us
    prep_len = spoil_start + sequence_data.objects["grad_spoil_inv"].duration
    ti_fixed = prep_len - inv_center + n_y // 2 * esp + exc_center
    tr_fixed = prep_len - ti_fixed + n_y * esp
    if ti_us < ti_fixed:
        raise ValueError(f"ti_us = {ti_us} is too short, at least {ti_fixed} us")
    if tr_us - ti_us < tr_fixed:
        raise ValueError(f"tr_us = {tr_us} is too short, "
                         f"at least {ti_us + tr_fixed} us")
    ti_delay = add_equation("equation_ti_delay", f"set(TI) - {ti_fixed}")
    tr_delay = add_equation("equation_tr_delay",
                            f"set(TR) - set(TI) - {tr_fixed}")

    # ==========================================================================
    # Instruction blocks and loops
    # ==========================================================================
    #   main: dummy TRs and loop over partitions, ctr(3)
    #     block_TR
    #       block_inversion, block_TI
    #       loop over lines, ctr(2): block_GRE
    #       block_recovery
    def block(name, message, steps, printing="on"):
        sequence_data.instructions[name] = Instruction(
            print_counter=printing, print_message=message, steps=steps)

    main_steps = [loop(3, n_z_enc, "block_TR")]
    if dummies > 0:
        main_steps.insert(0, loop(3, dummies, "block_TR_dummy"))
    block("main", "Running main loop", main_steps)
    for suffix in (("", "_dummy") if dummies > 0 else ("",)):
        block("block_TR" + suffix, "Running TR" + suffix, [
            RunBlock(block="block_inversion"),
            RunBlock(block="block_TI"),
            loop(2, n_y, "block_GRE" + suffix),
            RunBlock(block="block_recovery")])
        block("block_GRE" + suffix, "Gradient echo" + suffix,
              [step for step in gre_steps
               if not (suffix and step.action == "adc")], "off")
    block("block_inversion", "Inversion pulse and spoiler", [
        Init(gradients="logical"),
        Sync(object="ttl", time=0),
        grad_step("slice", "grad_slab_inv", 0),
        rf_step("rf_inversion", inv_rf_start),
        grad_step("slice", "grad_spoil_inv", spoil_start),
        Mark(time=int(prep_len)),
        Submit()])
    block("block_TI", "Waiting until TI",
          [Init(gradients="logical"), Mark(time=ti_delay), Submit()])
    block("block_recovery", "Waiting until TR",
          [Init(gradients="logical"), Mark(time=tr_delay), Submit()])

    # ==========================================================================
    # Settings, sequence information and summary
    # ==========================================================================
    sequence_data.settings = Settings(
        readout_os=readout_os, TE=te_us, TR=tr_us, TI=ti_us, partitions=n_z,
        base_resolution=n_x, pre_echo=pre_echo)
    # one number for a square in-plane FOV (the encoded z FOV is slices * dz)
    fovs = [whole(v) for v in (fov_x, fov_y, fov_z)]
    sequence_data.infos = Info(
        description=f"3D T1 MPRAGE, turbo factor {n_y}, {n_z} partitions and "
                    f"{n_z_enc - n_z} of oversampling, asymmetric echo",
        slices=n_z_enc,
        fov=fovs[0] if fovs[0] == fovs[1] else fovs,
        dz=whole(partition_thickness_mm),
        is3D=True,
        pelines=n_y,
        seqstring="MPRAGE",
        reconstruction="%SiemensIceProgs%\\IceProgram3D")

    scan_s = tr_us * 1e-6 * (n_z_enc + dummies)
    print(f"MPRAGE: {n_z_enc} partitions of {n_y} lines, echo spacing "
          f"{esp / 1000} ms, {pre_echo} of {n_x // 2} pixels before the echo, "
          f"bandwidth {1e6 / (n_x * dt_us):.1f} Hz/px, scan time "
          f"{int(scan_s // 60)}:{int(round(scan_s % 60)):02d} min")

    return sequence_data


# ==============================================================================
# Write mprage.mtrk and mprage.seq next to this script
# ==============================================================================
if __name__ == "__main__":
    mprage = mprage_generator()
    folder = Path(__file__).resolve().parent
    mtrk_file, seq_file = str(folder / "mprage.mtrk"), str(folder / "mprage.seq")
    with open(mtrk_file, "w") as sdlFileOut:
        options = jsbeautifier.default_options()
        options.indent_size = 4
        data_to_print = jsbeautifier.beautify(
            json.dumps(mprage.model_dump(mode="json")), options)
        sdlFileOut.write(re.sub(r'}, {', '},\n            {', data_to_print))
    mtrkToPulseqConverter(mtrk_file, seq_file, plot=False)
