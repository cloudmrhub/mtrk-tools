################################################################################
### mtrk project - SDL file generator designing a 2D multislice TSE sequence ###
### Version 0.1.0                                                            ###
################################################################################
"""
Emulates the Siemens XA60 protocol "AX T2 FS" of a knee scan at NYU:
a 2D multislice T2-weighted turbo spin echo with SPAIR fat suppression, a
saturation band, a flip-back ("restore") pulse at the end of the echo train and
parallel imaging with a separate single-shot reference scan.

The sequence is built from windows. Within a window there is at most one
gradient object per axis, one RF pulse and one readout, as the converters
require. The gradients of a window are one waveform per axis, given by the
breakpoints of a piecewise linear shape, so that the chains of overlapping
gradients of the Siemens sequence can be expressed.

Differences to the Siemens sequence: SLR pulses on constant slice gradients
instead of VERSE, and no noise scan.
"""

from functools import partial
from pathlib import Path

from sequence_helpers import *
import sequence_helpers as helpers
from mtrkToPulseqConverter import mtrkToPulseqConverter

import json
import jsbeautifier
import re
import numpy as np

# ==============================================================================
# Line ordering
# ==============================================================================
def sampling(n_y_fov, phase_oversampling, accel, etl):
    """
    Number of shots, of acquired lines and of lines of the k-space matrix.

    n_y_fov lines cover the field of view. The number
    of acquired lines is rounded up to whole echo trains.
    """
    n_min = n_y_fov * (1 + phase_oversampling)
    n_shots = int(np.ceil(n_min / accel / etl - 1e-9))
    n_acq = n_shots * etl
    n_pe = accel * n_acq - (accel - 1) * (n_acq % 2)
    return n_shots, n_acq, n_pe


def two_sided_order(n_shots, etl, center_echo):
    """
    Ordering of acquired lines. The acquired lines are counted by
    i = -(n_acq//2) ... (n_acq-1)//2, the phase-encoding line is accel*i.
    The first n_a shots go upwards through k-space, a block of n_a lines per
    echo, and pass the center at center_echo; the other n_b shots go downwards.
    Echo e (0-based) of shot s measures, wrapped into the range of i,
        start + e*n_a + s                    for s < n_a
        start - (e+1)*n_b + (s - n_a)        for s >= n_a

    Returns:
        n_a and start.
    """
    n_acq = n_shots * etl
    n_a = int(n_acq / 2 / (center_echo + 0.5) + 0.5)
    n_a = min(max(n_a, 1), n_shots)
    start = -(center_echo * n_a + n_a // 2)
    return n_a, start


def line_index(echo, shot, n_shots, etl, n_a, start):
    """Acquired line i of an echo, see two_sided_order."""
    n_acq, n_b = n_shots * etl, n_shots - n_a
    if shot < n_a:
        i = start + echo * n_a + shot
    else:
        i = start - (echo + 1) * n_b + (shot - n_a)
    low = -(n_acq // 2)
    return (i - low) % n_acq + low


# ==============================================================================
# Sequence generator
# ==============================================================================
def tse_generator(
    base_resolution: int = 272,
    phase_resolution: float = 0.75,
    phase_oversampling: float = 0.38,
    fov_mm: float = 140,
    n_slices: int = 4,
    slice_thickness_mm: float = 3,
    slice_gap_mm: float = 0.3,
    te_us: int = 55000,
    tr_us: int = 6550000,
    echo_train_length: int = 13,
    echo_spacing_us: int = 6890,
    accel: int = 2,
    ref_lines: int = 64,
    ref_resolution: int = 64,
    dwell_us: float = 12.4,
    flip_exc_deg: float = 90,
    flip_ref_deg: float = 125,
    flip_ref_first_deg: float = 152.5,
    flip_back: bool = True,
    fat_sat: bool = True,
    sat_band: bool = True,
    sat_position_mm: float = 91.55,
    sat_thickness_mm: float = 40,
    dummies: int = 1,
    system: System | None = None,
) -> PulseSequence:
    """
    Generates the 2D TSE sequence.

    accel is the parallel undersampling factor along the phase encoding
    direction. For accel > 1 a reference scan with ref_lines fully sampled lines
    (ref_resolution points along the readout) precedes the imaging scan, one
    echo train per slice; accel = 1 gives a fully sampled scan without it.

    All slices are acquired in every TR, the odd ones first (2nd, 4th, ...,
    1st, 3rd, ...). Scan time is about tr_us * (shots + dummies).

    te_us is the effective echo time asked for: the echo of the train closest to
    it samples the k-space center, and settings.TE holds the echo time obtained.
    dwell_us is the dwell time of a pixel, that is half of the ADC dwell time
    (2x oversampling); the bandwidth per pixel is 1/(base_resolution*dwell_us).

    The mdh counters of the file hold the shot ("segment") and the loop index of
    the slice ("slice"); the reconstruction finds the phase-encoding lines with
    line_index() from the values in settings.

    Returns:
        PulseSequence: The created sequence data object.
    """
    # ==========================================================================
    # Parameter checks and derived values
    # ==========================================================================
    system = System() if system is None else system
    grt_us = system.grt_us
    etl = echo_train_length
    os_factor = 2

    if accel < 1 or accel != int(accel):
        raise ValueError(f"accel has to be a positive integer, got {accel}")
    if etl < 2 or n_slices < 1 or dummies < 0:
        raise ValueError("echo_train_length >= 2, n_slices >= 1, dummies >= 0")
    if tr_us % grt_us or echo_spacing_us % grt_us:
        raise ValueError("tr_us and echo_spacing_us have to lie on the raster")

    n_y_fov = int(round(base_resolution * phase_resolution))
    n_shots, n_acq, n_pe = sampling(n_y_fov, phase_oversampling, accel, etl)
    fov_pe_mm = fov_mm * n_pe / n_y_fov  # including the phase oversampling
    center_echo = int(np.floor(te_us / echo_spacing_us + 0.5)) - 1
    if not 0 <= center_echo < etl:
        raise ValueError(f"te_us = {te_us} is outside the echo train")
    n_a, pe_start = two_sided_order(n_shots, etl, center_echo)
    n_b = n_shots - n_a

    sequence_data = PulseSequence()

    # ==========================================================================
    # File header
    # ==========================================================================
    sequence_data.file = File(format="Custom!", version=1,
                              measurement="tse_2d", system="Skyra-XQ")
    sequence_data.system = system

    # the shared helpers, for this sequence and its hardware
    loop = helpers.loop
    to_grid = partial(helpers.to_grid, grt_us=grt_us)
    add_array = partial(helpers.add_array, sequence_data)
    add_rf = partial(helpers.add_rf, sequence_data)
    add_equation = partial(helpers.add_equation, sequence_data)
    slr_pulse = partial(helpers.slr_pulse, rf_dt_us=system.rf_dt_us)
    hypsec_pulse = partial(helpers.hypsec_pulse, rf_dt_us=system.rf_dt_us)

    # ==========================================================================
    # Helpers: gradients
    # ==========================================================================
    def add_wave(name, points):
        """
        Gradient object from breakpoints (time [us], amplitude [mT/m]). The
        values are taken in the middle of the raster intervals, which keeps the
        area. Returns the name and the start of the object.
        """
        times, values = map(np.asarray, zip(*points))
        if np.any(np.diff(times) < 0):
            raise ValueError(f"{name}: the gradient does not fit, {points}")
        slew = np.abs(np.diff(values)) / np.maximum(np.diff(times), 1e-9) * 1e3
        peak = float(np.abs(values).max())
        if peak > system.gmax_mTm or slew.max() > system.slew_mTm_ms * 1.001:
            raise ValueError(f"{name}: {peak:.1f} mT/m, {slew.max():.0f} "
                             "mT/m/ms exceed the system limits")
        start = int(times[0] // grt_us) * grt_us
        count = (to_grid(times[-1]) - start) // grt_us
        samples = np.interp(start + (np.arange(count) + 0.5) * grt_us,
                            times, values, left=0, right=0)
        amplitude = float(np.abs(samples).max())
        add_array(name, samples / amplitude)
        sequence_data.objects[name] = GradientObject(
            array=name, duration=count * grt_us, tail=0, amplitude=amplitude)
        return name, start

    def area(points):
        times, values = map(np.asarray, zip(*points))
        return float(np.sum((values[1:] + values[:-1]) / 2 * np.diff(times)))

    def trap(start, ramp_up, duration, ramp_down, amplitude):
        """
        Trapezoid: duration includes the
        ramp up but not the ramp down.
        """
        return [(start, 0), (start + ramp_up, amplitude),
                (start + duration, amplitude),
                (start + duration + ramp_down, 0)]

    def lobe_with_area(start, stop, target):
        """Trapezoid from start to stop with this area [mT/m*us]."""
        ramp = min(200, to_grid((stop - start) / 3))
        amplitude = target / (stop - start - ramp)
        return [(start, 0), (start + ramp, amplitude),
                (stop - ramp, amplitude), (stop, 0)]

    # ==========================================================================
    # Helpers: slice positions and instruction steps
    # ==========================================================================
    # position (0 ... n_slices-1) of the slice acquired in loop step ctr(3)
    position = f"((2*ctr(3)+1)%{2 * (n_slices // 2) + 1})"
    slice_spacing_mm = slice_thickness_mm + slice_gap_mm

    def slice_offset(name, gradient_mTm):
        hz = GAMMA * gradient_mTm * 1e-3 * slice_spacing_mm * 1e-3
        return add_equation(name,
                            f"int({hz}*({position}-{(n_slices - 1) / 2}))")

    def grad_step(axis, wave):
        name, time = wave
        return Grad(axis=axis, object=name, time=int(time))

    def pe_step(wave, amplitude):
        name, time = wave
        return GradWithAmplitude(axis="phase", object=name, time=int(time),
                                 amplitude=amplitude)

    def adc_step(name, time):
        return Adc(object=name, time=int(time), frequency=0, phase=0,
                   added_phase=AddedPhase(type="float", float=0),
                   mdh={"segment": MdhOption(type="counter", counter=2),
                        "slice": MdhOption(type="counter", counter=3)})

    # ==========================================================================
    # RF pulses
    # ==========================================================================
    # duration [us], time-bandwidth product and widening of the slice
    def selective(tbw, duration_us, widening):
        thickness = widening * slice_thickness_mm
        amplitude = tbw / (duration_us * 1e-6 * GAMMA * thickness * 1e-3) * 1e3
        return amplitude, round(thickness, 2)

    exc_us, ref_us = 1536, 2048        # imaging scan
    rexc_us, rref_us = 1000, 1200      # reference scan
    exc_amp, _ = selective(3.8, exc_us, 1.66)
    ref_amp, ref_thickness = selective(2.6, ref_us, 1.06)
    rexc_amp, _ = selective(2.0, rexc_us, 1.78)
    rref_amp, rref_thickness = selective(2.2, rref_us, 1.94)

    exc_pulse = slr_pulse(3.8, exc_us, "ex")
    ref_pulse = slr_pulse(2.6, ref_us, "se")
    exc_freq = slice_offset("equation_freq_exc", exc_amp)
    ref_freq = slice_offset("equation_freq_ref", ref_amp)
    # CPMG: refocusing 90 deg, flip-back 180 deg from the excitation
    add_rf("rf_excitation", *exc_pulse, exc_us, flip_exc_deg, "excitation",
           slice_thickness_mm, exc_freq)
    add_rf("rf_flip_back", *exc_pulse, exc_us, flip_exc_deg, "preparation",
           slice_thickness_mm, exc_freq, phase_deg=180)
    for name, flip in (("rf_refocusing_first", flip_ref_first_deg),
                       ("rf_refocusing", flip_ref_deg)):
        add_rf(name, *ref_pulse, ref_us, flip, "refocusing", ref_thickness,
               ref_freq, phase_deg=90)

    def add_adc(name, samples):
        sequence_data.objects[name] = AdcReadout(
            duration=int(np.ceil(samples * dwell_us - 1e-6)), samples=samples,
            dwelltime=int(round(dwell_us * 1000)))
        return samples * dwell_us

    adc_us = add_adc("adc", base_resolution)
    read_amp = 1 / (GAMMA * fov_mm * 1e-3 * dwell_us * 1e-6) * 1e3
    sequence_data.objects["ttl"] = Ttl(duration=grt_us, event="osc0")

    # ==========================================================================
    # Echo train: timing shared by the imaging windows
    # ==========================================================================
    # An echo window starts ref_center_us before the center of its refocusing
    # pulse; the echo is half an echo spacing after that center.
    exc_center_us = 880       # center of the excitation in its window
    ref_center_us = 1135      # leaves the RF dead time before the pulse
    half_esp = echo_spacing_us // 2
    echo_us = ref_center_us + half_esp
    ro_half = to_grid(adc_us / 2)
    side_us = 600             # readout crushers next to the flat top
    rewind_us = 620
    esp_min = 2 * (ref_center_us + ro_half + rewind_us)  # spacing of the echoes
    if echo_spacing_us < esp_min:
        raise ValueError(f"echo_spacing_us has to be at least {esp_min}")

    ref_plateau_end = ref_center_us + to_grid(ref_us / 2) + 5
    crush_area = 15040        # about 1.9 cycles across a 3 mm slice

    def slice_gradient(amplitude, plateau_end, ramp=60):
        return [(0, 0), (ramp, amplitude), (plateau_end, amplitude),
                (plateau_end + ramp, 0)]

    # moments on the slice axis, before and after the center of a refocusing
    # pulse; balance: before + the preceding crusher = after = plateau + crusher
    ramp = 60
    ref_before = ref_amp * (ref_center_us - ramp / 2)
    ref_after = ref_amp * (ref_plateau_end + ramp / 2 - ref_center_us)
    pre_crush_area = crush_area + ref_after - ref_before
    exc_end = exc_center_us + to_grid(exc_us / 2) + 50
    exc_tail = exc_amp * (exc_end + ramp / 2 - exc_center_us)
    exc_head = exc_amp * (exc_center_us - ramp / 2)

    # readout: crusher, flat top, crusher; the two halves have equal areas
    read_crush_area = 11170
    side_amp = (read_crush_area - read_amp * 75) / (90 + 270 + 75)
    start = echo_us - ro_half - side_us
    stop = echo_us + ro_half + side_us
    read_points = [(start, 0), (start + 180, side_amp), (start + 450, side_amp),
                   (start + side_us, read_amp), (stop - side_us, read_amp),
                   (stop - 450, side_amp), (stop - 180, side_amp), (stop, 0)]
    read_half_area = area(read_points) / 2

    # phase encoding: blip before the readout and its rewinder, one object
    pre_start = ref_plateau_end      # the pulse has ended
    pre_stop = echo_us - ro_half
    rew_start = echo_us + ro_half
    blip = [(0, 0), (220, 1), (500, 1), (720, 0)]
    rewind = area(blip) / (rewind_us - 230)
    if pre_stop - pre_start < 720:
        raise ValueError("no time for the phase encoding blip")
    pe_points = [(pre_start + t, v) for t, v in blip] + [
        (rew_start, 0), (rew_start + 230, -rewind),
        (rew_start + rewind_us - 230, -rewind), (rew_start + rewind_us, 0)]
    # amplitude [mT/m] per phase-encoding line
    pe_per_line = 1 / (GAMMA * fov_pe_mm * 1e-3) * 1e9 / area(blip)
    pe_max = pe_per_line * (n_pe // 2 + accel) * max(1, rewind)
    if pe_max > system.gmax_mTm:
        raise ValueError(f"phase encoding needs {pe_max:.1f} mT/m")

    # normalized such that the step amplitude gives the blip amplitude
    pe_name, pe_time = add_wave("grad_phase", pe_points)
    scale = sequence_data.objects[pe_name].amplitude
    pe_wave = (pe_name, pe_time)

    read_wave = add_wave("grad_read", read_points)
    echo_slice_points = slice_gradient(ref_amp, ref_plateau_end) + lobe_with_area(
        ref_plateau_end + ramp, ref_plateau_end + ramp + 650, crush_area) \
        + lobe_with_area(echo_spacing_us - 610, echo_spacing_us,
                         pre_crush_area)
    echo_slice_wave = add_wave("grad_slice_echo", echo_slice_points)

    def echo_window(echo_expr, first=False):
        """Steps of one echo; echo_expr is the 0-based echo in the equation."""
        low = -(n_acq // 2)
        jump = f"({n_acq}-({echo_expr}+1)*{n_b}-{n_a}-{echo_expr}*{n_a})"
        line = (f"(({pe_start}+{echo_expr}*{n_a}+ctr(2)"
                f"+int(ctr(2)/{n_a})*{jump}-({low})+{2 * n_acq})%{n_acq}+({low}))")
        suffix = "first" if first else "loop"
        amplitude = add_equation(f"equation_pe_{suffix}",
                                 f"{pe_per_line * accel * scale}*{line}")
        return [
            rf_step("rf_refocusing_first" if first else "rf_refocusing",
                    ref_center_us - ref_us / 2),
            grad_step("slice", echo_slice_wave),
            pe_step(pe_wave, amplitude),
            grad_step("read", read_wave),
            adc_step("adc", round(echo_us - adc_us / 2))]

    # ==========================================================================
    # Excitation and flip-back windows
    # ==========================================================================
    exc_window_us = exc_center_us + half_esp - ref_center_us
    exc_slice = add_wave("grad_slice_exc", slice_gradient(exc_amp, exc_end)
                         + lobe_with_area(exc_end + ramp, exc_window_us,
                                          pre_crush_area - exc_tail))
    read_prephase = add_wave("grad_read_prephase", lobe_with_area(
        exc_end + ramp, exc_window_us, read_half_area))
    excitation = [grad_step("slice", exc_slice),
                  rf_step("rf_excitation", exc_center_us - exc_us / 2),
                  grad_step("read", read_prephase)]

    # flip-back: mirror image of excitation and first refocusing pulse
    back_start = echo_us - exc_center_us
    back_ref_slice = add_wave(
        "grad_slice_back", slice_gradient(ref_amp, ref_plateau_end)
        + lobe_with_area(ref_plateau_end + ramp, back_start,
                         crush_area - exc_head))
    read_rephase = add_wave("grad_read_rephase", lobe_with_area(
        ref_plateau_end + ramp, back_start, read_half_area))
    back_refocusing = [rf_step("rf_refocusing_first",
                               ref_center_us - ref_us / 2),
                       grad_step("slice", back_ref_slice),
                       grad_step("read", read_rephase)]
    back_slice = add_wave("grad_slice_flip_back",
                          slice_gradient(exc_amp, exc_end))
    back_excitation = [grad_step("slice", back_slice),
                       rf_step("rf_flip_back", exc_center_us - exc_us / 2)]
    back_excitation_us = 1800

    # ==========================================================================
    # Preparation: SPAIR, saturation band and spoilers
    # ==========================================================================
    preparation = []  # (steps, duration) per window
    if fat_sat:
        # hyperbolic secant on the fat resonance, mu = 3.75, peak B1 197 Hz
        spair_us = 23040
        magnitude, phase, flip = hypsec_pulse(spair_us, 266.7, 3.75, 197)
        add_rf("rf_fatsat", magnitude, phase, spair_us, flip, "preparation",
               slice_thickness_mm,
               int(round(-3.3e-6 * GAMMA * system.b0_T)))
        spoil = add_wave("grad_spoil_spair",
                         trap(23170, 440, 3770, 440, 21.96))
        preparation.append(([rf_step("rf_fatsat", 110),
                             grad_step("slice", spoil)], 64800))
    if sat_band:
        sat_us, sat_tbw = 3840, 6
        sat_amp = sat_tbw / (sat_us * 1e-6 * GAMMA
                             * 0.7 * sat_thickness_mm * 1e-3) * 1e3
        add_rf("rf_satband", *slr_pulse(sat_tbw, sat_us, "sat"), sat_us, 101.8,
               "saturation", sat_thickness_mm,
               int(round(GAMMA * sat_amp * 1e-3 * sat_position_mm * 1e-3)))
        sat_slice = add_wave("grad_slice_satband",
                             trap(0, 500, 4340, 500, sat_amp))
        preparation.append(([grad_step("slice", sat_slice),
                             rf_step("rf_satband", 500)], 4840))

    spoiler_phase = add_wave("grad_spoil_phase", trap(0, 250, 580, 250, 25.86))
    spoiler_slice = add_wave(
        "grad_spoil_slice", trap(0, 250, 580, 250, 25.86)
        + trap(830, 250, 1380, 250, 36.23))
    spoiler_read = add_wave("grad_spoil_read", trap(830, 250, 1380, 250, 7.25))
    preparation.append(([grad_step("phase", spoiler_phase),
                         grad_step("slice", spoiler_slice),
                         grad_step("read", spoiler_read)], 2460))

    end_read = add_wave("grad_spoil_end_read", trap(0, 250, 320, 250, 21.25))
    end_slice = add_wave("grad_spoil_end_slice", trap(0, 250, 320, 250, 26.88))
    end_spoiler = [grad_step("read", end_read), grad_step("slice", end_slice)]

    used_us = (sum(d for _, d in preparation) + exc_window_us
               + etl * echo_spacing_us)
    if flip_back:
        used_us += back_start + back_excitation_us
    nominal_us = 172360 + (etl - 13) * echo_spacing_us
    slot_us = max(nominal_us, used_us + 1000)
    end_us = slot_us - used_us
    if tr_us < n_slices * slot_us:
        raise ValueError(f"tr_us = {tr_us} is too short for {n_slices} slices, "
                         f"at least {n_slices * slot_us} us")

    # ==========================================================================
    # Reference scan of the parallel imaging
    # ==========================================================================
    ref_center_line = min(center_echo, ref_lines // 2)
    if accel > 1:
        rexc_center, rref_center = 610, 720
        rhalf = 2030                                # half the echo spacing
        rspacing = 2 * rhalf
        recho = rref_center + rhalf
        radc_us = add_adc("adc_ref", ref_resolution)
        rro_half = to_grid(radc_us / 2)

        rexc_freq = slice_offset("equation_freq_rexc", rexc_amp)
        rref_freq = slice_offset("equation_freq_rref", rref_amp)
        add_rf("rf_ref_excitation", *slr_pulse(2.0, rexc_us, "ex"), rexc_us,
               90, "excitation", slice_thickness_mm, rexc_freq)
        rref_pulse = slr_pulse(2.2, rref_us, "se")
        add_rf("rf_ref_refocusing_first", *rref_pulse, rref_us, 100,
               "refocusing", rref_thickness, rref_freq, phase_deg=90)
        add_rf("rf_ref_refocusing", *rref_pulse, rref_us, 20, "refocusing",
               rref_thickness, rref_freq, phase_deg=90)

        rplateau_end = rref_center + rref_us // 2 + 20
        rcrush_area = 19000
        r_before = rref_amp * (rref_center - ramp / 2)
        r_after = rref_amp * (rplateau_end + ramp / 2 - rref_center)
        r_pre_area = rcrush_area + r_after - r_before
        rslice = add_wave(
            "grad_slice_ref_echo", slice_gradient(rref_amp, rplateau_end)
            + lobe_with_area(rplateau_end + ramp, rplateau_end + ramp + 950,
                             rcrush_area)
            + lobe_with_area(rspacing - 900, rspacing, r_pre_area))

        rside_amp = (8040 - read_amp * 400 - read_amp * 60) / 240
        start, stop = recho - rro_half - 360, recho + rro_half + 360
        rread_points = [(start, 0), (start + 120, rside_amp),
                        (start + 240, rside_amp), (start + 360, read_amp),
                        (stop - 360, read_amp), (stop - 240, rside_amp),
                        (stop - 120, rside_amp), (stop, 0)]
        rread = add_wave("grad_read_ref", rread_points)

        rblip = [(0, 0), (180, 1), (320, 1), (500, 0)]
        rpe_points = [(rplateau_end + ramp + t, v) for t, v in rblip] \
            + [(recho + rro_half + 50 + t, -v) for t, v in rblip]
        rpe = add_wave("grad_phase_ref", rpe_points)
        rpe_per_line = 1 / (GAMMA * fov_pe_mm * 1e-3) * 1e9 / area(rblip) \
            * sequence_data.objects[rpe[0]].amplitude
        rpe_amp = add_equation("equation_pe_ref",
                               f"{rpe_per_line}*({ref_center_line}-ctr(2))")

        rexc_end = rexc_center + rexc_us // 2 + 20
        rexc_window_us = rexc_center + rhalf - rref_center
        rexc_slice = add_wave(
            "grad_slice_ref_exc", slice_gradient(rexc_amp, rexc_end)
            + lobe_with_area(rexc_end + ramp, rexc_window_us, r_pre_area
                             - rexc_amp * (rexc_end + ramp / 2 - rexc_center)))
        rprephase = add_wave("grad_read_ref_prephase", lobe_with_area(
            rexc_end + ramp, rexc_window_us, area(rread_points) / 2))
        ref_excitation = [grad_step("slice", rexc_slice),
                          rf_step("rf_ref_excitation",
                                  rexc_center - rexc_us / 2),
                          grad_step("read", rprephase)]
        ref_first = [rf_step("rf_ref_refocusing_first",
                             rref_center - rref_us / 2),
                     grad_step("slice", rslice), grad_step("read", rread)]
        ref_echo = [rf_step("rf_ref_refocusing", rref_center - rref_us / 2),
                    grad_step("slice", rslice), pe_step(rpe, rpe_amp),
                    grad_step("read", rread),
                    adc_step("adc_ref", round(recho - radc_us / 2))]

    # ==========================================================================
    # Instruction blocks and loops
    # ==========================================================================
    def block(name, message, steps, printing="on"):
        sequence_data.instructions[name] = Instruction(
            print_counter=printing, print_message=message,
            steps=[Init(gradients="logical"), *steps, Submit()])

    def window(name, message, steps, duration_us):
        block(name, message, [*steps, Mark(time=int(duration_us))], "off")
        return RunBlock(block=name)

    main_steps = []
    if accel > 1:
        block("block_ref_slice", "Reference scan of one slice", [
            window("block_ref_exc", "Excitation", ref_excitation,
                   rexc_window_us),
            window("block_ref_first", "First echo", ref_first, rspacing),
            Loop(counter=2, range=ref_lines, steps=[
                window("block_ref_echo", "Reference echo", ref_echo,
                       rspacing)])])
        main_steps.append(loop(3, n_slices, "block_ref_slice"))

    tr_rest_us = tr_us - n_slices * (tr_us // (10 * n_slices) * 10)
    for suffix in ("", "_dummy"):
        def strip(steps):
            return [s for s in steps if not (suffix and s.action == "adc")]
        parts = [window(f"block_prep{i}{suffix}", "Preparation",
                        ([Sync(object="ttl", time=0)] if i == 0 else []) + steps,
                        duration)
                 for i, (steps, duration) in enumerate(preparation)]
        parts.append(window("block_excitation" + suffix, "Excitation",
                            excitation, exc_window_us))
        parts.append(window("block_echo_first" + suffix, "First echo",
                            strip(echo_window("0", first=True)),
                            echo_spacing_us))
        parts.append(Loop(counter=4, range=etl - 1, steps=[
            window("block_echo" + suffix, "Echo",
                   strip(echo_window("(ctr(4)+1)")), echo_spacing_us)]))
        if flip_back:
            parts.append(window("block_back_refocusing" + suffix,
                                "Flip-back refocusing", back_refocusing,
                                back_start))
            parts.append(window("block_back_excitation" + suffix, "Flip-back",
                                back_excitation, back_excitation_us))
        parts.append(window("block_end" + suffix, "Spoiler", end_spoiler,
                            end_us))
        block("block_slice" + suffix, "Echo train" + suffix, parts)
        # the slices are spread evenly over TR: each is followed by a delay
        block("block_slot" + suffix, "Slice" + suffix, [
            RunBlock(block="block_slice" + suffix),
            RunBlock(block="block_recovery")])
        block("block_TR" + suffix, "Running TR" + suffix, [
            loop(3, n_slices, "block_slot" + suffix),
            *([RunBlock(block="block_tr_rest")] if tr_rest_us else [])])

    # a slot is TR/n_slices, rounded down to 10 us; the rest follows the last one
    slot_equation = f"int(set(TR)/{10 * n_slices})*10"
    recovery = add_equation("equation_tr_delay", f"{slot_equation} - {slot_us}")
    block("block_recovery", "Waiting for the next slice", [Mark(time=recovery)])
    if tr_rest_us:
        rest = add_equation("equation_tr_rest",
                            f"set(TR) - {n_slices}*{slot_equation}")
        block("block_tr_rest", "Waiting until TR", [Mark(time=rest)])
    if dummies > 0:
        main_steps.append(loop(2, dummies, "block_TR_dummy"))
    main_steps.append(loop(2, n_shots, "block_TR"))
    sequence_data.instructions["main"] = Instruction(
        print_counter="on", print_message="Running main loop", steps=main_steps)

    # ==========================================================================
    # Settings, sequence information and summary
    # ==========================================================================
    sequence_data.settings = Settings(
        readout_os=os_factor, TE=int((center_echo + 1) * echo_spacing_us),
        TR=tr_us, accel=int(accel), ref_lines=ref_lines if accel > 1 else 0,
        ref_center_line=ref_center_line, shots=n_shots, etl=etl, n_a=n_a,
        pe_start=pe_start, pe_lines=n_pe, pe_lines_fov=n_y_fov,
        base_resolution=base_resolution,
        slice_spacing_um=int(round(slice_spacing_mm * 1000)))

    fov = int(fov_mm) if float(fov_mm).is_integer() else fov_mm
    thickness = int(slice_thickness_mm) if float(slice_thickness_mm).is_integer() \
                else slice_thickness_mm
    sequence_data.infos = Info(
        description=f"2D T2 TSE, parallel imaging factor {accel}, {n_shots} "
                    f"shots of {etl} echoes, interleaved slices",
        slices=n_slices,
        fov=fov,
        dz=thickness,
        is3D=False,
        pelines=n_pe,
        seqstring="TSE",
        reconstruction="%SiemensIceProgs%\\IceProgram2D")

    scan_s = tr_us * 1e-6 * (n_shots + dummies)
    print(f"TSE: {n_shots} shots of {etl} echoes, {n_acq} of {n_pe} lines "
          f"(factor {accel}), effective TE "
          f"{(center_echo + 1) * echo_spacing_us / 1000} ms, one slice takes "
          f"{slot_us / 1000} ms, scan time {int(scan_s // 60)}:"
          f"{int(round(scan_s % 60)):02d} min without the reference scan")

    return sequence_data


# ==============================================================================
# Write tse.mtrk and tse.seq next to this script
# ==============================================================================
if __name__ == "__main__":
    tse = tse_generator()
    folder = Path(__file__).resolve().parent
    mtrk_file, seq_file = str(folder / "tse.mtrk"), str(folder / "tse.seq")
    with open(mtrk_file, "w") as sdlFileOut:
        options = jsbeautifier.default_options()
        options.indent_size = 4
        data_to_print = jsbeautifier.beautify(
            json.dumps(tse.model_dump(mode="json")), options)
        sdlFileOut.write(re.sub(r'}, {', '},\n            {', data_to_print))
    mtrkToPulseqConverter(mtrk_file, seq_file, plot=False)
