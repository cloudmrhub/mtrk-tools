################################################################################
### mtrk project - SDL file generator designing a 2D spin echo sequence      ###
### Version 0.2.0                                                            ###
### Anais Artiges and the mtrk project team at NYU                           ###
################################################################################
"""
2D single-slice Cartesian spin echo: one phase-encoding line per TR.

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
import jsbeautifier
import re
import numpy as np


def se2d_generator(
    n_x: int = 128,
    n_y: int = 128,
    fov_mm: float = 260,
    slice_thickness_mm: float = 5,
    te_us: int = 20000,
    tr_us: int = 5000000,
    flip_exc_deg: int = 90,
    flip_ref_deg: int = 180,
    bandwidth_per_pixel: float = 781.25,
    rf_duration_us: int = 2560,
    rf_tbw: float = 4,
    crusher_cycles: float = 5,
    readout_os: int = 2,
    system: System | None = None,
) -> PulseSequence:
    """
    Generates the 2D spin echo sequence.

    Excitation and refocusing use the same sinc pulse. rf_tbw is its
    time-bandwidth product, which sets the slice-selection gradient; it does not
    change the pulse. crusher_cycles is the dephasing in cycles across the slice
    of each crusher (on all three axes, around the refocusing pulse) and of the
    spoiler at the end of the TR (slice axis).

    Returns:
        PulseSequence: The created sequence data object.
    """
    system = System() if system is None else system
    grt_us = system.grt_us

    if n_x % 2 or n_y % 2:
        raise ValueError("n_x and n_y have to be even")
    if te_us % (2 * grt_us) or tr_us % grt_us:
        raise ValueError(f"te_us has to be a multiple of {2 * grt_us} us and "
                         f"tr_us of {grt_us} us")
    dt_us = dwell_time_us(bandwidth_per_pixel, n_x, readout_os)

    sequence_data = PulseSequence()
    sequence_data.file = File(format="Custom!", version=1,
                              measurement="se_2d", system="Skyra-XQ")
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
                / (GAMMA * slice_thickness_mm * 1e-3) * 1e3   # mT/m
    slice_wf, _ = symmetric_gradient(slice_amp, rf_duration_us, margin_us,
                                     system)
    slice_len = add_grad("grad_slice", slice_wf, slice_amp)
    rf_start = slice_len // 2 - rf_duration_us // 2  # centered on the gradient
    rf_center = rf_start + rf_duration_us // 2

    samples, _ = helpers.rf_samples(rf_duration_us, system.rf_dt_us)
    magnitude, phase = pulse_designer("sinc", [samples, 1])
    for name, flip, purpose in (("rf_excitation", flip_exc_deg, "excitation"),
                                ("rf_refocusing", flip_ref_deg, "refocusing")):
        add_rf(name, magnitude, phase, rf_duration_us, flip, purpose,
               whole(slice_thickness_mm))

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

    sequence_data.objects["adc"] = AdcReadout(
        duration=adc_len, samples=n_x, dwelltime=int(round(dt_us * 1000)))
    sequence_data.objects["ttl"] = Ttl(duration=grt_us, event="osc0")

    # ==========================================================================
    # Timing
    # ==========================================================================
    encode_len = max(prephase_len, phase_len)
    # the refocusing gradient starts at TE/2, the echo is at rf_center + TE
    min_half_te = max(
        slice_len + rephase_len + crush_len,
        slice_len + crush_len + encode_len + read_before_echo - rf_center)
    if te_us // 2 < min_half_te:
        raise ValueError(f"te_us = {te_us} is too short, "
                         f"at least {2 * min_half_te} us")
    read_end = rf_center - read_before_echo + read_len  # after TE
    min_tr = te_us + read_end + max(phase_len, crush_len)
    if tr_us < min_tr:
        raise ValueError(f"tr_us = {tr_us} is too short, at least {min_tr} us")

    def at_half_te(name, offset):
        return add_equation(f"equation_{name}", f"set(TE)/2+({offset})")

    def at_te(name, offset):
        return add_equation(f"equation_{name}", f"set(TE)+({offset})")

    crush1_time = at_half_te("crusher_1", -crush_len)
    refocus_time = at_half_te("refocus_gradient", 0)
    rf_refocus_time = at_half_te("rf_refocusing", rf_start)
    crush2_time = at_half_te("crusher_2", slice_len)
    encode_time = at_te("encoding", rf_center - read_before_echo - encode_len)
    read_time = at_te("readout", rf_center - read_before_echo)
    adc_time = at_te("adc", rf_center - adc_before_echo)
    end_time = at_te("readout_end", read_end)
    tr_time = add_equation("equation_tr", "set(TR)")

    # ==========================================================================
    # Events of one TR
    # ==========================================================================
    def grad_step(axis, name, time):
        return Grad(axis=axis, object=name, time=time)

    def rf_step(name, time):
        return Rf(object=name, time=time,
                  added_phase=AddedPhase(type="float", float=0))

    def phase_step(name, time, sign):
        text = f"{sign * step_amp}*(ctr(2)-{n_y // 2})"
        return GradWithAmplitude(
            axis="phase", object="grad_phase", time=time,
            amplitude=add_equation(f"equation_{name}", text))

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
        grad_step("slice", "grad_slice", refocus_time),
        rf_step("rf_refocusing", rf_refocus_time),
        *[grad_step(axis, "grad_crush", crush2_time)
          for axis in ("slice", "phase", "read")],
        # encoding and readout
        grad_step("read", "grad_read_prephase", encode_time),
        phase_step("phase_encode", encode_time, 1),
        grad_step("read", "grad_read", read_time),
        Adc(object="adc", time=adc_time, frequency=0, phase=0,
            added_phase=AddedPhase(type="float", float=0),
            # TODO: "line" should follow the phase-encoding loop (counter 2);
            # to be changed together with add_cartesian_readout
            mdh={"line": MdhOption(type="counter", counter=0),
                 "first_scan_slice": MdhOption(type="counter", counter=0,
                                               target=0),
                 "last_scan_slice": MdhOption(type="counter", counter=0,
                                              target=n_y)}),
        # rewinder and spoiler
        phase_step("phase_rewind", end_time, -1),
        grad_step("slice", "grad_crush", end_time),
        Mark(time=tr_time),
        Submit()]

    sequence_data.instructions["main"] = Instruction(
        print_counter="on", print_message="Looping over lines",
        steps=[loop(2, n_y, "block_TR")])
    sequence_data.instructions["block_TR"] = Instruction(
        print_counter="on", print_message="Spin echo", steps=steps)

    # ==========================================================================
    # Settings and sequence information
    # ==========================================================================
    sequence_data.settings = Settings(
        readout_os=readout_os, TE=te_us, TR=tr_us, base_resolution=n_x)
    sequence_data.infos = Info(
        description="Spin Echo 2D Sequence",
        slices=1,
        fov=whole(fov_mm),
        dz=whole(slice_thickness_mm),
        is3D=False,
        pelines=n_y,
        seqstring="YARRA",
        reconstruction="%SiemensIceProgs%\\IceProgram2D")

    scan_s = int(round(n_y * tr_us * 1e-6))
    print(f"SE 2D: {n_x} x {n_y}, slice {slice_thickness_mm} mm, bandwidth "
          f"{1e6 / (n_x * dt_us):.1f} Hz/px, scan time "
          f"{scan_s // 60}:{scan_s % 60:02d} min")

    return sequence_data


# ==============================================================================
# Write se2d.mtrk and se2d.seq next to this script
# ==============================================================================
if __name__ == "__main__":
    se2d = se2d_generator()
    folder = Path(__file__).resolve().parent
    mtrk_file, seq_file = str(folder / "se2d.mtrk"), str(folder / "se2d.seq")
    with open(mtrk_file, "w") as sdlFileOut:
        options = jsbeautifier.default_options()
        options.indent_size = 4
        data_to_print = jsbeautifier.beautify(
            json.dumps(se2d.model_dump(mode="json")), options)
        sdlFileOut.write(re.sub(r'}, {', '},\n            {', data_to_print))
    mtrkToPulseqConverter(mtrk_file, seq_file, plot=False)
