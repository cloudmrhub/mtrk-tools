################################################################################
### mtrk project - SDL file generator designing a 3D T1 MPRAGE sequence      ###
### Version 0.1.0                                                            ###
### UltraVioletAI plan-based implementation - 10/09/2026                     ###
################################################################################

from SDL_read_write.pydanticSDLHandler import *
from simpleWaveformGenerator import *
from ReadoutBlocks.mtrkReadoutBlockGenerator import add_cartesian_readout, dwell_time_us
from mtrkToPulseqConverter import *

import json
import jsbeautifier
import re
import numpy as np


def add_dummy_cycles(sequence_data, dummies):
    """
    Plays `dummies` TR periods before the phase-encoding loop. The blocks are
    copies of the imaging blocks without the ADC, so RF, gradients and timing
    are identical.
    """
    def dummy_copy(name, replaced_block=None):
        # blocks added by the readout generator are plain dicts
        steps = []
        for step in dict(sequence_data.instructions[name])["steps"]:
            if step.action == "adc":
                continue
            if step.action == "loop":
                step = Loop(counter=step.counter, range=step.range,
                            steps=[swap(s, replaced_block) for s in step.steps])
            steps.append(swap(step, replaced_block))
        sequence_data.instructions[name + "_dummy"] = Instruction(
            print_counter="on",
            print_message="Dummy cycle: " + name,
            steps=steps)

    def swap(step, replaced_block):
        if step.action == "run_block" and step.block == replaced_block:
            return RunBlock(block=replaced_block + "_dummy")
        return step

    if "block_cartesian" in sequence_data.instructions:
        dummy_copy("block_cartesian")
        dummy_copy("block_pe2", "block_cartesian")
    else:
        dummy_copy("block_pe2")
    dummy_copy("block_pe2_loop", "block_pe2")
    dummy_copy("block_pe1", "block_pe2_loop")

    # the blocks use ctr(3), the line counter, which therefore has to be set here
    # too: the dummies step through the first lines. The pe1 loop restarts it.
    dummy_loop = Loop(counter=3, range=dummies,
                      steps=[RunBlock(block="block_pe1_dummy")])
    steps = sequence_data.instructions["block_pe1_loop"].steps
    steps.insert(1, dummy_loop)  # after init, before the pe1 loop


def check_timing(sequence_data):
    """
    Raises a ValueError if a delay is shorter than the events it has to contain.
    The duration of these blocks is set by their mark.
    """
    settings = sequence_data.settings
    grt_us = sequence_data.system.grt_us
    for block, setting in (("block_GRE", "TE"), ("block_TI", "TI"),
                           ("block_recovery", "TR")):
        steps = sequence_data.instructions[block].steps
        mark = next(step for step in steps if step.action == "mark")
        equation = sequence_data.equations[mark.time.equation].equation
        delay = eval(re.sub(r"set\((\w+)\)",
                            lambda m: str(settings.get(m.group(1))), equation))
        needed = max((step.time + sequence_data.objects[step.object].duration
                      for step in steps if step.action in ("rf", "grad")),
                     default=0)
        if delay < needed:
            minimum = int(np.ceil((settings.get(setting) + needed - delay) / grt_us)) * grt_us
            raise ValueError(f"{setting} = {settings.get(setting)} us is too short, "
                             f"at least {minimum} us is needed")


def slab_select_gradient(tbw, rf_us, slab_mm, system):
    """
    Trapezoid selecting a slab of slab_mm with an RF pulse of duration rf_us and
    time-bandwidth product tbw. The flat top is extended where the ramps are
    shorter than the RF dead or ringdown time of the system.

    Returns:
        normalized waveform, amplitude [mT/m], RF start time [us] and the area
        [mT/m*us] between the RF center and the end of the gradient.
    """
    amp = tbw / (rf_us*1e-6 * 42.577e6 * slab_mm*1e-3) * 1e3
    if amp > system.gmax_mTm:
        raise ValueError(f"slab selection needs {amp:.1f} mT/m, "
                         f"more than {system.gmax_mTm}")
    grt_us = system.grt_us
    ramp_pts = max(1, int(np.ceil(amp / system.slew_mTm_ms * 1e3 / grt_us)))
    lead_pts, tail_pts = (
        max(0, int(np.ceil(time / grt_us)) - (ramp_pts + 1))
        for time in (system.rf_dead_time_us, system.rf_ringdown_time_us))
    waveform = np.concatenate((np.linspace(0, 1, ramp_pts + 1),
                               np.ones(lead_pts + int(np.ceil(rf_us / grt_us)) + tail_pts),
                               np.linspace(1, 0, ramp_pts + 1)))
    rf_start = (ramp_pts + 1 + lead_pts) * grt_us  # on the flat top
    played = np.concatenate(([0], np.cumsum(waveform))) * grt_us
    until_center = np.interp((rf_start + rf_us/2) / grt_us,
                             np.arange(len(played)), played)
    return waveform, amp, rf_start, amp * (played[-1] - until_center)


def mprage_generator(
    n_x: int = 256,
    n_y: int = 256,
    n_z: int = 8,
    fov_mm: float | tuple[float, float, float] = [256, 256, 32],
    te_us: int = 4000,
    ti_us: int = 907000,
    tr_us: int = 2200000,
    flip_exc_deg: int = 9,
    exc_duration_us: int = 1280,
    flip_prep_deg: int = 180,
    prep_duration_us: int = 5120,
    readout_os: int = 2,
    system: System | None = None,
    insert_readout: bool = True,
    dummies: int = 2,
    rf_spoil_increment_deg: int = 50,
    slice_oversampling: int = 33,
    bandwidth_per_pixel: float | None = None,
) -> PulseSequence:
    """
    Generates a 3D T1-weighted MPRAGE sequence data object with a slab-selective 180 deg inversion pulse
    and slab-selective small flip GRE readout. Cartesian readout is inserted via the
    add_cartesian_readout helper.

    ti_us is measured from the center of the inversion pulse to the excitation
    at the center of the partition train (kz = 0), tr_us from one inversion
    pulse to the next.

    dummies is the number of TR periods (inversion, TI, excitations and
    recovery, without ADC) played before the first acquisition.
    rf_spoil_increment_deg is the RF-spoiling phase increment.

    system holds the hardware limits (the defaults of the System class are
    those of a Skyra, 45 mT/m gradients). It is written to the file, the gradients are designed within it and
    the RF and ADC events leave room for the dead and ringdown times.

    The excitation slab is as thick as the z FOV, the inversion slab 25% thicker.

    The inner TR is not a setting: it is the shortest one that fits TE, the
    readout and the spoilers, that is TE plus a part fixed at generation time.

    slice_oversampling is given in percent of n_z. The number of additional
    partitions is rounded up to an even number; they keep the partition
    thickness, extend the encoded z FOV equally on both sides and have to be
    discarded in the reconstruction. infos.slices and the z value of infos.fov
    describe the encoded volume.
    A ValueError is raised if TE, TI or TR are too short.

    bandwidth_per_pixel [Hz] sets the ADC dwell time, 1 / (n_x * dwell); it is
    rounded to what the ADC raster allows. Without it the dwell time is 10 us.
    Gradients and event times use system.grt_us, the RF pulses system.rf_dt_us.

    Returns:
        PulseSequence: The created sequence data object.
    """
    system = System() if system is None else system

    grt_us = system.grt_us    # gradient raster time
    rf_dt_us = system.rf_dt_us  # time between RF samples
    # ADC dwell time
    dt_us = dwell_time_us(bandwidth_per_pixel, n_x, readout_os)

    # event times have to lie on the gradient raster
    for name, value in (("te_us", te_us), ("ti_us", ti_us), ("tr_us", tr_us)):
        if value % grt_us != 0:
            raise ValueError(f"{name} has to be a multiple of {grt_us} us, got {value}")

    if n_z % 2 != 0:
        raise ValueError(f"n_z has to be even, got {n_z}")
    if slice_oversampling < 0:
        raise ValueError("slice_oversampling cannot be negative")
    if dummies < 0:
        raise ValueError(f"dummies cannot be negative, got {dummies}")
    if dummies > n_y:
        raise ValueError(f"dummies cannot be more than n_y = {n_y}, got {dummies}")
    extra_partitions = int(np.ceil(round(n_z * slice_oversampling / 100, 6)))
    extra_partitions += extra_partitions % 2
    n_z_enc = n_z + extra_partitions  # encoded partitions

    fov_x, fov_y, fov_z = tuple(float(x)*1e-3 for x in (fov_mm, fov_mm, fov_mm)) if isinstance(fov_mm, (int, float)) else tuple(float(x)*1e-3 for x in fov_mm)

    # Root sequence object
    sequence_data = PulseSequence()

    # Header: File and Settings
    sequence_data.file = File(
        format="Custom!",
        version=1,
        measurement="mprage_3d",
        system="Skyra-XQ",
    )

    sequence_data.system = system

    # Settings allow extra integer values (TE/TR/TI)
    sequence_data.settings = Settings(
        readout_os=readout_os,
        TE=te_us,
        TR=tr_us,
        TI=ti_us,
        slice_oversampling=slice_oversampling,
    )

    # Info for reconstruction and scan description
    # slab thicknesses in mm, not necessarily integers; the inversion slab is
    # wider so that the edges of the excited slab are fully inverted
    slab_mm = round(fov_z*1e3, 6)
    slab_mm = int(slab_mm) if slab_mm.is_integer() else slab_mm
    prep_slab_mm = round(1.25 * slab_mm, 6)
    prep_slab_mm = int(prep_slab_mm) if prep_slab_mm.is_integer() else prep_slab_mm

    # encoded z FOV, including the oversampling
    fov_z_enc = fov_z * n_z_enc / n_z

    # one number for a square in-plane FOV (as before), else [x, y, z]
    fovs_mm = [round(value*1e3, 6) for value in (fov_x, fov_y, fov_z_enc)]
    fovs_mm = [int(value) if value.is_integer() else value for value in fovs_mm]
    fov_info = fovs_mm[0] if fovs_mm[0] == fovs_mm[1] else fovs_mm

    # partition thickness in mm, not necessarily an integer
    dz = round(fov_z*1e3 / n_z, 6)
    dz = int(dz) if dz.is_integer() else dz
    sequence_data.infos = Info(
        description="3D T1 MPRAGE Sequence",
        slices=n_z_enc,
        fov=fov_info,
        dz=dz,
        is3D=True,
        pelines=n_y,
        seqstring="MPRAGE",
        reconstruction="%SiemensIceProgs%\\IceProgram3D",
    )

    # Waveform design constants
    gamma = 42.577e6  # Hz/T

    # RF waveforms
    # Preparation RF (180 deg inversion): slab-selective SLR pulse
    prep_tbw = 6  # time-bandwidth product
    prep_mag, prep_phase = pulse_designer(
        "slr", [prep_tbw, int(prep_duration_us/rf_dt_us), 0.01, 0.01, "inv", "ls"])
    prep_interleaved = []
    for i in range(len(prep_mag)):
        prep_interleaved.append(prep_mag[i])
        prep_interleaved.append(prep_phase[i])
    # Excitation RF (small flip): slab-selective SLR pulse
    exc_tbw = 6
    exc_mag, exc_phase = pulse_designer(
        "slr", [exc_tbw, int(exc_duration_us/rf_dt_us), 0.01, 0.01, "st", "ls"])
    exc_interleaved = []
    for i in range(len(exc_mag)):
        exc_interleaved.append(exc_mag[i])
        exc_interleaved.append(exc_phase[i])

    # Spoiler gradients (use ramp-sampled trapezoids on x/y/z)
    # Use modest dephasing area similar to SE sample
    dephasing = 4 * np.pi
    # 4 pi of dephasing across one voxel on each axis
    spoil_gradient_area_x = dephasing / (2 * np.pi * gamma * 1e-6 * (fov_x / n_x)) * 1e3  # mT/m*s
    spoil_gradient_area_y = dephasing / (2 * np.pi * gamma * 1e-6 * (fov_y / n_y)) * 1e3  # mT/m*s
    spoil_gradient_area_z = dephasing / (2 * np.pi * gamma * 1e-6 * (fov_z / n_z)) * 1e3  # mT/m*s
    grad_spoil_x_wf, grad_spoil_x_amp, _, _, _ = ramp_sampled_trap_grad(
        spoil_gradient_area_x, system.gmax_mTm, system.slew_mTm_ms, grt_us
    )
    grad_spoil_y_wf, grad_spoil_y_amp, _, _, _ = ramp_sampled_trap_grad(
        spoil_gradient_area_y, system.gmax_mTm, system.slew_mTm_ms, grt_us
    )
    grad_spoil_z_wf, grad_spoil_z_amp, _, _, _ = ramp_sampled_trap_grad(
        spoil_gradient_area_z, system.gmax_mTm, system.slew_mTm_ms, grt_us
    )

    # Slab-selection gradients for the inversion and excitation pulses
    prep_rf_us = len(prep_mag) * rf_dt_us
    slab_wf, slab_amp, prep_rf_start, _ = slab_select_gradient(
        prep_tbw, prep_rf_us, prep_slab_mm, system)
    prep_center = prep_rf_start + prep_rf_us / 2
    exc_rf_us = len(exc_mag) * rf_dt_us
    exc_slab_wf, exc_slab_amp, exc_rf_start, rephase_area = slab_select_gradient(
        exc_tbw, exc_rf_us, slab_mm, system)
    exc_center = exc_rf_start + exc_rf_us / 2
    rephase_wf, rephase_amp, _, _, _ = ramp_sampled_trap_grad(
        rephase_area, system.gmax_mTm, system.slew_mTm_ms, grt_us)

    # Arrays section population
    rf_pulse_array = GradientTemplate(
        encoding="text",
        type="complex_float",
        size=int(len(prep_interleaved) / 2),
        data=prep_interleaved,
    )
    rf_exc_array = GradientTemplate(
        encoding="text",
        type="complex_float",
        size=int(len(exc_interleaved) / 2),
        data=exc_interleaved,
    )

    grad_spoil_x = GradientTemplate(
        encoding="text",
        type="float",
        size=len(grad_spoil_x_wf[0]),
        data=grad_spoil_x_wf[0])
    grad_spoil_y = GradientTemplate(
        encoding="text",
        type="float",
        size=len(grad_spoil_y_wf[0]),
        data=grad_spoil_y_wf[0])
    grad_spoil_z = GradientTemplate(
        encoding="text",
        type="float",
        size=len(grad_spoil_z_wf[0]),
        data=grad_spoil_z_wf[0])

    sequence_data.arrays.update(
        {
            "rf_pulse": rf_pulse_array,
            "rf_exc": rf_exc_array,
            "grad_spoil_x": grad_spoil_x,
            "grad_spoil_y": grad_spoil_y,
            "grad_spoil_z": grad_spoil_z,
            "grad_slab_prep": GradientTemplate(
                encoding="text", type="float",
                size=len(slab_wf), data=slab_wf),
            "grad_slab_exc": GradientTemplate(
                encoding="text", type="float",
                size=len(exc_slab_wf), data=exc_slab_wf),
            "grad_rephase_exc": GradientTemplate(
                encoding="text", type="float",
                size=len(rephase_wf[0]), data=rephase_wf[0]),
        }
    )

    # Objects section population
    rf_prep_obj = RfExcitation(
        array="rf_pulse",
        duration=len(prep_interleaved)/2 * rf_dt_us,
        initial_phase=0,
        thickness=prep_slab_mm,
        flipangle=flip_prep_deg,
        purpose="preparation",
    )

    rf_excitation = RfExcitation(
        array="rf_exc",
        duration=len(exc_interleaved)/2 * rf_dt_us,
        initial_phase=0,
        thickness=slab_mm,
        flipangle=flip_exc_deg,
        purpose="excitation",
    )

    # Synchronizing with system
    # Object
    ttl_sync = Ttl(
        duration=grt_us,
        event="osc0")
    
    # Event
    sync_event = Sync(
        object="ttl",
        time=0)

    # Object    
    grad_spoil_x_obj = GradientObject(
        array="grad_spoil_x",
        duration=len(grad_spoil_x_wf[0]) * grt_us,
        tail=0,
        amplitude=grad_spoil_x_amp,
    )
    grad_spoil_y_obj = GradientObject(
        array="grad_spoil_y",
        duration=len(grad_spoil_y_wf[0]) * grt_us,
        tail=0,
        amplitude=grad_spoil_y_amp,
    )
    grad_spoil_z_obj = GradientObject(
        array="grad_spoil_z",
        duration=len(grad_spoil_z_wf[0]) * grt_us,
        tail=0,
        amplitude=grad_spoil_z_amp,
    )

    grad_slab_prep_obj = GradientObject(
        array="grad_slab_prep",
        duration=len(slab_wf) * grt_us,
        tail=0,
        amplitude=slab_amp,
    )

    grad_slab_exc_obj = GradientObject(
        array="grad_slab_exc",
        duration=len(exc_slab_wf) * grt_us,
        tail=0,
        amplitude=exc_slab_amp,
    )
    grad_rephase_exc_obj = GradientObject(
        array="grad_rephase_exc",
        duration=len(rephase_wf[0]) * grt_us,
        tail=0,
        amplitude=-rephase_amp,
    )

    sequence_data.objects.update(
        {
            "grad_slab_exc_obj": grad_slab_exc_obj,
            "grad_rephase_exc_obj": grad_rephase_exc_obj,
            "grad_slab_prep_obj": grad_slab_prep_obj,
            "rf_prep_obj": rf_prep_obj,
            "rf_excitation": rf_excitation,
            "grad_spoil_x_obj": grad_spoil_x_obj,
            "grad_spoil_y_obj": grad_spoil_y_obj,
            "grad_spoil_z_obj": grad_spoil_z_obj,
            "ttl": ttl_sync
        }
    )

    # Instruction blocks
    sequence_data.instructions.update(
        {
            "main": {},
            "block_pe1_loop": {},
            "block_pe1": {},
            "block_TI": {},
            "block_pe2_loop": {},
            "block_pe2": {},
            "block_GRE": {},
            "block_spoiler": {},
        }
    )

    # main
    #   block_pe1_loop - loop, one loop per phase encode (pe1, y-encoding)
    #       block_pe1
    #           block_TI
    #           block_pe2_loop - loop, one loop per partition (pe2, z-encoding)
    #               block_pe2
    #                   block_GRE
    #                   add-in block cartesian-readout
    #                   block_spoiler
    #           block_recovery

    sequence_data.instructions["main"] = Instruction(
        print_counter="on", 
        print_message="Running main loop", 
        steps=[])
    sequence_data.instructions["block_pe1_loop"] = Instruction(
        print_counter="on", 
        print_message="Looping over TI-events (pe1)", 
        steps=[])
    sequence_data.instructions["block_pe1"] = Instruction(
        print_counter="on", 
        print_message="Phase Encoding", 
        steps=[])
    sequence_data.instructions["block_TI"] = Instruction(
        print_counter="on", 
        print_message="Inversion pulse, spoilers and TI", 
        steps=[])
    sequence_data.instructions["block_pe2_loop"] = Instruction(
        print_counter="on", 
        print_message="Looping over pe2-lines", 
        steps=[])
    sequence_data.instructions["block_pe2"] = Instruction(
        print_counter="on", 
        print_message="Running inner TR, slice encoding", 
        steps=[])
    sequence_data.instructions["block_GRE"] = Instruction(
        print_counter="on",
        print_message="GRE block (RF + TE)",
        steps=[])
    sequence_data.instructions["block_spoiler"] = Instruction(
        print_counter="on", 
        print_message="Spoiler and inner TR block", 
        steps=[])
    sequence_data.instructions["block_recovery"] = Instruction(
        print_counter="on", 
        print_message="Recovery delay block", 
        steps=[])

    # Loops
    main_loop = Loop(
        counter=1, 
        range=1, 
        steps=[RunBlock(
            action="run_block",
            block="block_pe1_loop")])
    sequence_data.instructions["main"].steps.append(main_loop)
    pe1_encoding_loop = Loop(
        counter=3,
        range=sequence_data.infos.pelines,
        steps=[RunBlock(block="block_pe1")])
    pe1_loop_events = [
        Init(gradients="logical"),
        pe1_encoding_loop,
        Submit()]
    sequence_data.instructions["block_pe1_loop"].steps.extend(pe1_loop_events)
    pe2_encoding_loop = Loop(
        counter=2,
        range=sequence_data.infos.slices,
        steps=[RunBlock(block="block_pe2")])
    pe2_loop_events = [
        Init(gradients="logical"),
        pe2_encoding_loop,
        Submit()]
    sequence_data.instructions["block_pe2_loop"].steps.extend(pe2_loop_events)

    # super-blocks
    pe1_events = [
        Init(gradients="logical"),
        RunBlock(block="block_TI"),
        RunBlock(block="block_pe2_loop"),
        RunBlock(block="block_recovery"),
        Submit()]
    sequence_data.instructions["block_pe1"].steps.extend(pe1_events)

    pe2_events = [
        Init(gradients="logical"),
        RunBlock(block="block_GRE"),
        RunBlock(block="block_spoiler"),
        Submit()]
    sequence_data.instructions["block_pe2"].steps.extend(pe2_events)

    # event blocks
    # block_TI
    rf_prep_event = Rf(
        object="rf_prep_obj",
        time=prep_rf_start,
        added_phase=AddedPhase(type="float", float=0),
    )
    slab_prep_event = Grad(axis="slice", object="grad_slab_prep_obj", time=0)
    # Place spoilers after the slab gradient (times are absolute per block)
    spoil_x_event = Grad(axis="read", object="grad_spoil_x_obj", time=grad_slab_prep_obj.duration + grt_us)
    spoil_y_event = Grad(axis="phase", object="grad_spoil_y_obj", time=grad_slab_prep_obj.duration + grt_us)
    spoil_z_event = Grad(axis="slice", object="grad_spoil_z_obj", time=grad_slab_prep_obj.duration + grt_us)

    equation_ref_ti = EquationRef(type="equation", equation="equation_ti_event")
    # kz = 0 is partition n_z_enc/2, that many inner TRs after the first one
    trs_to_center = n_z_enc // 2
    equation_ti_event = Equation(equation="set(TI)" + \
                                 " - " + str(trs_to_center) + "*TRI" + \
                                 " + " + str(prep_center) + \
                                 " - " + str(exc_center))
    ti_mark = Mark(time=equation_ref_ti)

    ti_events = [
        Init(gradients="logical"), 
        sync_event,
        slab_prep_event,
        rf_prep_event, 
        spoil_x_event, 
        spoil_y_event, 
        spoil_z_event, 
        ti_mark, 
        Submit()]
    sequence_data.instructions["block_TI"].steps.extend(ti_events)

    # GRE block events (slab-selective excitation and rephaser)
    slab_exc_event = Grad(axis="slice", object="grad_slab_exc_obj", time=0)
    rephase_exc_event = Grad(axis="slice", object="grad_rephase_exc_obj",
                             time=grad_slab_exc_obj.duration)
    rf_exc_event = Rf(
        object="rf_excitation",
        time=exc_rf_start,
        added_phase=AddedPhase(type="float", float=0),
    )
    equation_ref_te = EquationRef(type="equation", equation="equation_te_event")
    equation_te_event = Equation(equation="set(TE) " + \
                                 " + " + str(exc_center))
    te_mark = Mark(time=equation_ref_te)

    # RF spoiling: advances the phase in float register 0 (register 1 holds the
    # increment), which the excitation and ADC events use as added_phase
    rf_spoil_step = Calc(type="float_rfspoil", float=0,
                         increment=rf_spoil_increment_deg)

    gre_events = [
        rf_spoil_step,
        Init(gradients="logical"), 
        slab_exc_event, 
        rf_exc_event, 
        rephase_exc_event, 
        te_mark, 
        Submit()]
    sequence_data.instructions["block_GRE"].steps.extend(gre_events)

    # Spoiler block (post readout) + TR mark
    post_spoil_x_event = Grad(axis="read", object="grad_spoil_x_obj", time=0)
    post_spoil_y_event = Grad(axis="phase", object="grad_spoil_y_obj", time=0)
    post_spoil_z_event = Grad(axis="slice", object="grad_spoil_z_obj", time=0)

    equation_ref_tri = EquationRef(type="equation", equation="equation_tri_event")
    # placeholder: the readout generator appends minus its duration after the echo
    equation_tri_event = Equation(equation="0")
    tri_mark = Mark(time=equation_ref_tri)

    spoiler_events = [
        Init(gradients="logical"), 
        post_spoil_x_event, 
        post_spoil_y_event, 
        post_spoil_z_event, 
        tri_mark, 
        Submit()]
    sequence_data.instructions["block_spoiler"].steps.extend(spoiler_events)

    # Recovery block (between ky lines)
    equation_ref_tr = EquationRef(type="equation", equation="equation_tr_event")
    # TR minus the duration of block_TI and of the partition loop
    equation_tr_event = Equation(equation="set(TR) - set(TI)" + \
                                 " + " + str(trs_to_center) + "*TRI" + \
                                 " - " + str(n_z_enc) + "*TRI" + \
                                 " - " + str(prep_center) + \
                                 " + " + str(exc_center))
    tr_mark = Mark(time=equation_ref_tr)

    recovery_events = [
        Init(gradients="logical"), 
        tr_mark, 
        Submit()
    ]
    sequence_data.instructions["block_recovery"].steps.extend(recovery_events)

    # Equations table
    sequence_data.equations.update(
        {
            "equation_ti_event": equation_ti_event,
            "equation_te_event": equation_te_event,
            "equation_tri_event": equation_tri_event,
            "equation_tr_event": equation_tr_event,
        }
    )

    # Insert cartesian readout into the TR pipeline and align TE/TR marks
    if insert_readout:
        add_cartesian_readout(
            sequence_data,
            "block_pe2",
            "block_GRE",
            "block_spoiler",
            (fov_x*1e3, fov_y*1e3, fov_z_enc*1e3),
            (n_x, n_y, n_z_enc),
            dt_us = dt_us,
            system = system,
        )

    # Minimum inner TR: excitation block (TE + exc_center - readout before the
    # echo), readout block and spoilers. The spoiler block just holds the spoilers.
    after_echo_us = -eval(sequence_data.equations.pop("equation_tri_event").equation)
    spoiler_us = max(obj.duration for obj in
                     (grad_spoil_x_obj, grad_spoil_y_obj, grad_spoil_z_obj))
    tri_mark.time = spoiler_us
    tri = f"(set(TE) + {int(exc_center + after_echo_us + spoiler_us)})"
    for name in ("equation_ti_event", "equation_tr_event"):
        equation = sequence_data.equations[name]
        equation.equation = equation.equation.replace("TRI", tri)

    check_timing(sequence_data)

    if dummies > 0:
        add_dummy_cycles(sequence_data, dummies)

    return sequence_data


mprage = mprage_generator(n_x=128, n_y=128, n_z=24, fov_mm=(256, 256, 48), bandwidth_per_pixel=260)
with open("mprage.mtrk", "w") as sdlFileOut:
    options = jsbeautifier.default_options()
    options.indent_size = 4
    data_to_print = jsbeautifier.beautify(json.dumps(mprage.model_dump(mode="json")), options)
    sdlFileOut.write(re.sub(r'}, {', '},\n            {', data_to_print)) #purely aesthetic 
mtrkToPulseqConverter("mprage.mtrk", "mprage.seq")
