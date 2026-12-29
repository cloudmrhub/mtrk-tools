################################################################################
### mtrk project - SDL file generator designing a 2D T2-FLAIR TSE sequence   ###
### Version 0.1.0                                                            ###
################################################################################

from sequence_helpers import *
import sequence_helpers as helpers
# found through sequence_helpers, which adds mtrk_designer_api to the path
from ReadoutBlocks.mtrkReadoutBlockGenerator import adc_readout, dwell_time_us
from mtrkToPulseqConverter import mtrkToPulseqConverter

import json
import jsbeautifier
import re
import numpy as np
from functools import partial
from pathlib import Path

# =============================================================================
# Sequence generator
# =============================================================================
def flair_generator(
    n_x: int = 320,
    n_y: int = 256,
    n_slices: int = 2,
    fov_mm: float | tuple[float, float] = 220,
    slice_thickness_mm: float = 5,
    slice_gap_mm: float = 0.5,
    te_us: int = 93000,
    ti_us: int = 2500000,
    tr_us: int = 9000000,
    echo_train_length: int = 16,
    concatenations: int = 2,
    bandwidth_per_pixel: float | None = 274,
    echo_spacing_us: int | None = 7780,
    flip_exc_deg: int = 90,
    flip_ref_deg: int = 150,
    flip_ref_first_deg: int = 165,
    fat_sat: bool = True,
    flip_fat_deg: float = 111.8,
    exc_duration_us: int = 1536,
    ref_duration_us: int = 2048,
    inv_duration_us: int = 10240,
    fat_duration_us: int = 5120,
    exc_tbw: float = 3.7,
    ref_tbw: float = 2.6,
    exc_thickness_factor: float = 1.68,
    ref_thickness_factor: float = 1.07,
    inv_thickness_factor: float = 2.31,
    inv_beta: float = 674.35,
    inv_mu: float = 5.0,
    inv_b1_hz: float = 497.0,
    dummies: int = 1,
    readout_os: int = 2,
    system: System | None = None,
) -> PulseSequence:
    """
    Generates a 2D multislice T2-weighted FLAIR sequence: slice-selective 180 deg
    inversion, TI, and a turbo spin echo readout. Default parameters follow a 
    Siemens XA60 T2-FLAIR TSE protocol as set up at NYU on a 3T Prisma scanner.

    The slices are divided over `concatenations` interleaved groups. Within one
    TR all slices of a group are inverted one after the other, and after TI they
    are read out in the same order and with the same spacing, so every slice has
    the same TI. Scan time is tr_us * (n_y / echo_train_length + dummies) *
    concatenations.

    ti_us is measured from the center of the inversion pulse to the center of
    the excitation, tr_us from one inversion of a slice to the next. te_us is the
    effective echo time: the echo of the train closest to it samples
    the k-space center, and settings.TE holds the echo time obtained.
    echo_spacing_us is the echo spacing.

    The RF pulses follow the Siemens XA60 T2-FLAIR TSE protocol, without VERSE: 
    SLR excitation and refocusing pulses whose time-bandwidth products and
    widths (*_thickness_factor times the slice thickness, in the slice gradient)
    reproduce its simulated slice profiles, a first refocusing pulse with its own
    flip angle, a Gaussian fat saturation pulse, and its hyperbolic secant
    adiabatic inversion with AM parameter inv_beta [rad/s], FM parameter inv_mu
    and peak B1 inv_b1_hz [Hz].

    Phase-encoding lines are ordered as in the Siemens protocol (without its
    parallel imaging). The first n_a shots go through k-space upwards from its
    negative edge, a block of n_a lines per echo, and pass the center at the
    echo nearest to te_us. The other n_b = n_shots - n_a shots go downwards from
    the positive edge. With k measured from the center, echo e of shot s is
        k = -n_y/2 + e*n_a + s               for s < n_a
        k = n_y/2 - (e+1)*n_b + (s - n_a)    for s >= n_a
    For an effective echo early in the train no such split exists; then every
    echo gets a block of n_shots lines, in cyclic order (n_a = n_shots).
    The mdh counters of the file cannot express this, so "segment" holds the shot
    and "slice" the position within the concatenation, and the reconstruction
    has to reorder the data with the equations "equation_pe_<echo>".

    Returns:
        PulseSequence: The created sequence data object.
    """
    # =========================================================================
    # Parameter checks and derived values
    # =========================================================================
    system = System() if system is None else system
    grt_us = system.grt_us
    rf_dt_us = system.rf_dt_us
    etl = echo_train_length
    dt_us = dwell_time_us(bandwidth_per_pixel, n_x, readout_os)

    for name, value in (("ti_us", ti_us), ("tr_us", tr_us)):
        if value % grt_us != 0:
            raise ValueError(f"{name} has to be a multiple of {grt_us} us, got {value}")
    if etl < 2 or etl % 2 or n_y % etl:
        raise ValueError("echo_train_length has to be even and divide n_y")
    if concatenations < 1 or n_slices % concatenations:
        raise ValueError("concatenations has to divide n_slices")
    if dummies < 0:
        raise ValueError(f"dummies cannot be negative, got {dummies}")
    n_shots = n_y // etl
    n_per_tr = n_slices // concatenations  # slices per TR
    fov_x, fov_y = (fov_mm, fov_mm) if isinstance(fov_mm, (int, float)) else fov_mm

    # =========================================================================
    # File header
    # =========================================================================
    sequence_data = PulseSequence()
    sequence_data.file = File(format="Custom!", version=1,
                              measurement="flair_2d", system="Skyra-XQ")
    sequence_data.system = system

    # the shared helpers, for this sequence and its hardware
    to_grid = partial(helpers.to_grid, grt_us=grt_us)
    add_array = partial(helpers.add_array, sequence_data)
    add_rf = partial(helpers.add_rf, sequence_data)
    add_equation = partial(helpers.add_equation, sequence_data)
    slr_pulse = partial(helpers.slr_pulse, rf_dt_us=rf_dt_us)
    gaussian_pulse = partial(helpers.gaussian_pulse, rf_dt_us=rf_dt_us)
    hypsec_pulse = partial(helpers.hypsec_pulse, rf_dt_us=rf_dt_us)

    # =========================================================================
    # Helpers: arrays and gradient objects
    # =========================================================================
    def add_grad(name, waveform, amplitude, array=None):
        if array is None:
            array = name
            add_array(array, waveform)
        sequence_data.objects[name] = GradientObject(
            array=array, duration=len(waveform) * grt_us, tail=0,
            amplitude=amplitude)
        return len(waveform) * grt_us

    # =========================================================================
    # Helpers: equations and slice positions
    # =========================================================================
    ## Slice positions: slot ctr(3) of concatenation ctr(1), interleaved
    def slice_offset(name, gradient_mTm):
        hz_per_slice = GAMMA * gradient_mTm * 1e-3 * \
                       (slice_thickness_mm + slice_gap_mm) * 1e-3
        return add_equation(name, f"int({hz_per_slice}*(ctr(3)*{concatenations}"
                                  f"+ctr(1)-{(n_slices - 1) / 2}))")

    # =========================================================================
    # RF pulses and slice-selection gradients
    # =========================================================================
    exc_thickness = round(exc_thickness_factor * slice_thickness_mm, 2)
    ref_thickness = round(ref_thickness_factor * slice_thickness_mm, 2)
    inv_thickness = round(inv_thickness_factor * slice_thickness_mm, 2)
    margin_us = max(system.rf_dead_time_us, system.rf_ringdown_time_us)

    def slice_selection(prefix, bandwidth_hz, duration_us, thickness):
        amp = bandwidth_hz / (GAMMA * thickness * 1e-3) * 1e3
        waveform, _ = symmetric_gradient(amp, duration_us, margin_us, system)
        length = add_grad(prefix, waveform, amp)
        rf_start = length // 2 - duration_us // 2  # centered on the gradient
        return amp, waveform, rf_start, length

    exc_amp, exc_wf, exc_start, exc_len = slice_selection(
        "grad_slice_exc", exc_tbw / (exc_duration_us * 1e-6), exc_duration_us,
        exc_thickness)
    ref_amp, ref_wf, ref_start, ref_len = slice_selection(
        "grad_slice_ref", ref_tbw / (ref_duration_us * 1e-6), ref_duration_us,
        ref_thickness)
    # the hyperbolic secant sweeps over mu * beta / pi [Hz]
    inv_amp, inv_wf, inv_start, inv_len = slice_selection(
        "grad_slice_inv", inv_mu * inv_beta / np.pi, inv_duration_us,
        inv_thickness)

    # "thickness" of the excitation is the nominal one, as the converter takes
    # the field of view across the slices from it
    add_rf("rf_excitation", *slr_pulse(exc_tbw, exc_duration_us, "ex"),
           exc_duration_us, flip_exc_deg, "excitation", slice_thickness_mm,
           slice_offset("equation_freq_exc", exc_amp))
    # CPMG: refocusing pulses 90 deg out of phase with the excitation
    ref_pulse = slr_pulse(ref_tbw, ref_duration_us, "se")
    ref_freq = slice_offset("equation_freq_ref", ref_amp)
    for name, flip in (("rf_refocusing_first", flip_ref_first_deg),
                       ("rf_refocusing", flip_ref_deg)):
        add_rf(name, *ref_pulse, ref_duration_us, flip, "refocusing",
               ref_thickness, ref_freq, phase_deg=90)
    inv_magnitude, inv_phase, inv_flip = hypsec_pulse(
        inv_duration_us, inv_beta, inv_mu, inv_b1_hz)
    add_rf("rf_inversion", inv_magnitude, inv_phase, inv_duration_us, inv_flip,
           "preparation", inv_thickness,
           slice_offset("equation_freq_inv", inv_amp))

    exc_center = int(exc_start + exc_duration_us / 2)   # from the gradient start
    inv_center = int(inv_start + inv_duration_us / 2)

    # =========================================================================
    # Readout and ADC
    # =========================================================================
    read_amp = 1 / (GAMMA * fov_x * 1e-3 * dt_us * 1e-6) * 1e3
    adc_us = n_x * dt_us
    read_wf, _ = symmetric_gradient(read_amp, adc_us, system.adc_dead_time_us, system)
    read_len = add_grad("grad_read", read_wf, read_amp)
    prew_wf, prew_amp = trapezoid(read_amp * np.sum(read_wf) * grt_us / 2, system)
    prew_len = add_grad("grad_read_prephase", prew_wf, prew_amp)
    sequence_data.objects["adc"] = adc_readout(n_x, dt_us)

    # =========================================================================
    # Phase encoding
    # =========================================================================
    ## Phase encoding: one shape, scaled by an equation for every echo and shot
    pe_wf, pe_amp = trapezoid(n_y / 2 / (GAMMA * fov_y * 1e-3) * 1e9, system)
    pe_len = add_grad("grad_phase", pe_wf, pe_amp)
    pe_step = pe_amp / (n_y / 2)

    # =========================================================================
    # Slice rephaser and crushers
    # =========================================================================
    ## Slice rephaser and crushers (4 pi across the slice)
    reph_wf, reph_amp = trapezoid(-exc_amp * np.sum(exc_wf) * grt_us / 2, system)
    reph_len = add_grad("grad_rephase", reph_wf, reph_amp)
    cycle_area = 1e9 / (GAMMA * slice_thickness_mm * 1e-3)  # 2 pi across a slice
    crush_wf, crush_amp = trapezoid(2 * cycle_area, system)
    crush_len = add_grad("grad_crusher", crush_wf, crush_amp)

    # =========================================================================
    # Spoilers
    # =========================================================================
    def add_spoiler(name, timing, amplitudes):
        """
        One trapezoid on the axes with a nonzero amplitude [mT/m], given as
        (phase, read, slice). Returns its length and a function which makes the
        steps for a start time.
        """
        waveform = lobe(*timing, system)
        add_array(name, waveform)
        steps = []
        for axis, amplitude in zip(("phase", "read", "slice"), amplitudes):
            if amplitude:
                add_grad(f"{name}_{axis}", waveform, amplitude, array=name)
                steps.append((axis, f"{name}_{axis}"))
        return len(waveform) * grt_us, lambda time: [
            Grad(axis=axis, object=obj, time=int(time)) for axis, obj in steps]

    inv_spoil_len, inv_spoil = add_spoiler(
        "grad_spoil_inv", (800, 9000, 600), (0, 0, 8.0))
    exc1_spoil_len, exc1_spoil = add_spoiler(
        "grad_spoil_exc1", (170, 890, 170), (16.85, 0, 16.85))
    exc2_spoil_len, exc2_spoil = add_spoiler(
        "grad_spoil_exc2", (170, 2270, 170), (0, 7.69, 22.03))
    end_spoil_len, end_spoil = add_spoiler(
        "grad_spoil_end", (170, 960, 170), (0, 18.18, 8.96))

    sequence_data.objects["ttl"] = Ttl(duration=grt_us, event="osc0")

    # =========================================================================
    # Echo spacing and effective echo time
    # =========================================================================
    ## Timing of the echo train, all times relative to the start of block_TSE
    ref_half, read_half = ref_len // 2, read_len // 2
    half_esp = max(
        # 180 pulse, crusher / phase encoding, half the readout
        ref_half + max(crush_len, pe_len) + read_half,
        # excitation, rephaser and crusher / readout prephaser, 180 pulse
        exc_len - exc_center + max(reph_len + crush_len, prew_len) + ref_half)
    esp = 2 * half_esp
    if echo_spacing_us is not None:
        if echo_spacing_us % (2 * grt_us) != 0 or echo_spacing_us < esp:
            raise ValueError(f"echo_spacing_us has to be a multiple of "
                             f"{2 * grt_us} us and at least {esp} us, got "
                             f"{echo_spacing_us}")
        esp, half_esp = echo_spacing_us, echo_spacing_us // 2
    center_echo = int(np.floor(te_us / esp + 0.5)) - 1  # 0-based
    if not 0 <= center_echo < etl:
        raise ValueError(f"te_us = {te_us} is outside the echo train, "
                         f"{esp} to {etl * esp} us")

    # =========================================================================
    # Line ordering
    # =========================================================================
    ## Line ordering: n_a shots from the negative edge of k-space, n_b from the
    ## positive one. n_a puts the k-space center into the block of center_echo.
    n_a = int(n_y / 2 / (center_echo + 0.5) + 0.5)
    two_sided = (n_shots / 2 <= n_a <= n_shots and
                 center_echo * n_a <= n_y // 2 < (center_echo + 1) * n_a)
    if not two_sided:
        n_a = n_shots
    n_b = n_shots - n_a

    # =========================================================================
    # Helpers: instruction steps
    # =========================================================================
    def grad_step(axis, name, time):
        return Grad(axis=axis, object=name, time=int(time))

    # =========================================================================
    # Fat saturation module
    # =========================================================================
    ## Fat saturation: spectrally selective pulse on the fat resonance between
    ## two spoilers of opposite polarity
    fat_events, fat_len = lambda start: [], 0
    if fat_sat:
        fat_hz = int(round(-3.3e-6 * GAMMA * system.b0_T))
        add_rf("rf_fatsat", *gaussian_pulse(fat_duration_us, 1000),
               fat_duration_us, flip_fat_deg, "saturation", slice_thickness_mm,
               fat_hz)
        pre_len, pre_spoil = add_spoiler(
            "grad_spoil_fat_pre", (500, 3000, 500), (8.0, -8.0, -8.0))
        post_len, post_spoil = add_spoiler(
            "grad_spoil_fat_post", (500, 3000, 500), (-8.0, 8.0, 8.0))
        # between the pulse and the spoilers; Siemens has 40 us, too short here
        gap_us = to_grid(margin_us)
        fat_rf = pre_len + gap_us
        fat_post = to_grid(fat_rf + fat_duration_us + gap_us)
        fat_len = fat_post + post_len

        def fat_events(start):
            return [*pre_spoil(start), rf_step("rf_fatsat", start + fat_rf),
                    *post_spoil(start + fat_post)]

    # =========================================================================
    # Echo train: excitation
    # =========================================================================
    exc_grad_start = fat_len + exc1_spoil_len + exc2_spoil_len
    tse_events = [Sync(object="ttl", time=0), *fat_events(0),
                  *exc1_spoil(fat_len), *exc2_spoil(fat_len + exc1_spoil_len)]

    exc_time = exc_grad_start + exc_center  # center of the excitation
    exc_end = exc_grad_start + exc_len
    tse_events += [
        grad_step("slice", "grad_slice_exc", exc_grad_start),
        rf_step("rf_excitation", exc_grad_start + exc_start),
        grad_step("slice", "grad_rephase", exc_end),
        grad_step("read", "grad_read_prephase", exc_end)]

    # =========================================================================
    # Echo train: refocusing, encoding and readout
    # =========================================================================
    for echo in range(etl):
        ref_center = exc_time + half_esp + echo * esp
        echo_center = ref_center + half_esp
        read_start = echo_center - read_half
        # line of this echo, relative to the k-space center, for shot ctr(2);
        # int(ctr(2)/n_a) is 1 for the shots coming from the positive edge
        if two_sided:
            first_a = echo * n_a - n_y // 2
            first_b = n_y // 2 - (echo + 1) * n_b - n_a
        else:
            first_a = first_b = \
                (etl // 2 + echo - center_echo) % etl * n_shots - n_y // 2
        line = f"({first_a}+ctr(2)+int(ctr(2)/{n_a})*({first_b - first_a}))"
        encode = add_equation(f"equation_pe_{echo}", f"{pe_step}*{line}")
        rewind = add_equation(f"equation_pe_rewind_{echo}",
                              f"{-pe_step}*{line}")
        tse_events += [
            grad_step("slice", "grad_crusher", ref_center - ref_half - crush_len),
            grad_step("slice", "grad_slice_ref", ref_center - ref_half),
            rf_step("rf_refocusing_first" if echo == 0 else "rf_refocusing",
                    ref_center - ref_half + ref_start),
            grad_step("slice", "grad_crusher", ref_center + ref_half),
            GradWithAmplitude(axis="phase", object="grad_phase",
                              time=read_start - pe_len, amplitude=encode),
            grad_step("read", "grad_read", read_start),
            # the ADC is not bound to the gradient raster: centered on the echo
            Adc(object="adc", time=int(round(echo_center - adc_us / 2)),
                frequency=0, phase=0,
                added_phase=AddedPhase(type="float", float=0),
                mdh={"segment": MdhOption(type="counter", counter=2),
                     "slice": MdhOption(type="counter", counter=3)}),
            GradWithAmplitude(axis="phase", object="grad_phase",
                              time=read_start + read_len, amplitude=rewind)]

    train_end = echo_center + read_half
    tse_events += end_spoil(train_end)
    tse_us = train_end + max(end_spoil_len, pe_len)

    # =========================================================================
    # Inversion module
    # =========================================================================
    inv_events = [
        Sync(object="ttl", time=0),
        grad_step("slice", "grad_slice_inv", 0),
        rf_step("rf_inversion", inv_start),
        *inv_spoil(inv_len),
        *fat_events(inv_len + inv_spoil_len)]

    # inversions and readouts have the same spacing, so TI is the same for all
    slot_us = max(tse_us, inv_len + inv_spoil_len + fat_len)

    # =========================================================================
    # TI and TR delays
    # =========================================================================
    group_us = n_per_tr * slot_us
    ti_fixed = group_us + exc_time - inv_center
    tr_fixed = group_us - exc_time + inv_center
    if ti_us < ti_fixed:
        raise ValueError(f"ti_us = {ti_us} is too short for {n_per_tr} slices per "
                         f"TR, at least {ti_fixed} us is needed; use more "
                         "concatenations or fewer slices")
    if tr_us - ti_us < tr_fixed:
        raise ValueError(f"tr_us = {tr_us} is too short, at least "
                         f"{ti_us + tr_fixed} us is needed")
    ti_delay = add_equation("equation_ti_delay", f"set(TI) - {ti_fixed}")
    tr_delay = add_equation("equation_tr_delay", f"set(TR) - set(TI) - {tr_fixed}")

    # =========================================================================
    # Instruction blocks and loops
    # =========================================================================
    #   main: loop over concatenations, ctr(1)
    #     block_concat: dummy TRs and loop over shots, ctr(2)
    #       block_TR
    #         loop over slices, ctr(3): block_inversion
    #         block_TI
    #         loop over slices, ctr(3): block_TSE
    #         block_recovery
    def block(name, message, steps):
        sequence_data.instructions[name] = Instruction(
            print_counter="on", print_message=message,
            steps=[Init(gradients="logical"), *steps, Submit()])

    sequence_data.instructions["main"] = Instruction(
        print_counter="on", print_message="Running main loop",
        steps=[loop(1, concatenations, "block_concat")])
    concat_steps = [loop(2, n_shots, "block_TR")]
    if dummies > 0:
        concat_steps.insert(0, loop(2, dummies, "block_TR_dummy"))
    block("block_concat", "Looping over shots", concat_steps)

    suffixes = ("", "_dummy") if dummies > 0 else ("",)
    for suffix in suffixes:
        block("block_TR" + suffix, "Running TR" + suffix, [
            loop(3, n_per_tr, "block_inversion"),
            RunBlock(block="block_TI"),
            loop(3, n_per_tr, "block_TSE" + suffix),
            RunBlock(block="block_recovery")])
        block("block_TSE" + suffix, "Echo train" + suffix, [
            *(step for step in tse_events
              if not (suffix and step.action == "adc")),
            Mark(time=int(slot_us))])
    block("block_inversion", "Inversion of one slice",
          [*inv_events, Mark(time=int(slot_us))])
    block("block_TI", "Waiting until TI", [Mark(time=ti_delay)])
    block("block_recovery", "Waiting until TR", [Mark(time=tr_delay)])

    # =========================================================================
    # Settings, sequence information and summary
    # =========================================================================
    sequence_data.settings = Settings(
        readout_os=readout_os, TE=int((center_echo + 1) * esp), TR=tr_us, TI=ti_us,
        base_resolution=n_x)

    fovs = [int(v) if float(v).is_integer() else v for v in (fov_x, fov_y)]
    thickness = int(slice_thickness_mm) if float(slice_thickness_mm).is_integer() \
                else slice_thickness_mm
    sequence_data.infos = Info(
        description=f"2D T2-FLAIR TSE; line order given by equation_pe_<echo>, "
                    f"{n_a} shots from the negative and {n_b} from the positive "
                    f"edge of k-space; interleaved slices, {concatenations} "
                    f"concatenations",
        slices=n_slices,
        fov=fovs[0] if fovs[0] == fovs[1] else fovs,
        dz=thickness,
        is3D=False,
        pelines=n_y,
        seqstring="FLAIR",
        reconstruction="%SiemensIceProgs%\\IceProgram2D")

    scan_s = tr_us * 1e-6 * (n_shots + dummies) * concatenations
    print(f"FLAIR: echo spacing {esp/1000} ms, effective TE "
          f"{(center_echo + 1) * esp / 1000} ms, scan time "
          f"{int(scan_s // 60)}:{int(round(scan_s % 60)):02d} min")

    return sequence_data


# =============================================================================
# Write flair.mtrk and flair.seq next to this script
# =============================================================================
if __name__ == "__main__":
    flair = flair_generator()
    folder = Path(__file__).resolve().parent
    mtrk_file, seq_file = str(folder / "flair.mtrk"), str(folder / "flair.seq")
    with open(mtrk_file, "w") as sdlFileOut:
        options = jsbeautifier.default_options()
        options.indent_size = 4
        data_to_print = jsbeautifier.beautify(
            json.dumps(flair.model_dump(mode="json")), options)
        sdlFileOut.write(re.sub(r'}, {', '},\n            {', data_to_print))  # purely aesthetic
    mtrkToPulseqConverter(mtrk_file, seq_file, plot=False)
