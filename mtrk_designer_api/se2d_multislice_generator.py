################################################################################
### mtrk project - SDL file generator designing a spin echo 2D sequence      ###
### Version 0.1.1                                                            ###
### Anais Artiges and the mtrk project team at NYU - 06/24/2025              ###
################################################################################  

from SDL_read_write.pydanticSDLHandler import *
from simpleWaveformGenerator import *
from ReadoutBlocks.mtrkReadoutBlockGenerator import add_cartesian_readout, dwell_time_us
import json
import jsbeautifier
import re
import numpy as np

def se2dms_generator(system: System = None,
                     bandwidth_per_pixel: float = None):
    """
    Generates a spin echo 2D multislice sequence data object.

    Args:
        system (System): hardware limits, the defaults if None. They are written
            to the file and used to design the gradients and the readout.

    Returns:
        SequenceData: The created sequence data object.
    """

    ### Creating the sequence data object
    sequence_data = PulseSequence()
    sequence_data.system = System() if system is None else system
    system = sequence_data.system
    
    ### Filling the header part of the SDL file

    ## Sequence file and system technical specifications
    sequence_data.file = File(
        format="Custom!",
        version=1,
        measurement="abc",
        system="Skyra-XQ")

    ## Sequence-related general settings

    TE = 20000  # Echo time in us
    TR = 5000000  # Repetition time in us

    sequence_data.settings = Settings(
        readout_os=2,
        TE=TE,
        TR=TR)

    ## Information for reconstruction
    sequence_data.infos = Info(
        description="Spin Echo 2D MultiSlice Sequence",
        slices=6,
        fov=260,
        dz=5,
        is3D=False,
        pelines=128,
        seqstring="YARRA",
        reconstruction="%SiemensIceProgs%\\IceProgram2D")
    
    ### Calculating waveforms

    ## RF excitation and refocusing pulse

    grt_us = sequence_data.system.grt_us    # gradient raster time
    rf_dt_us = sequence_data.system.rf_dt_us  # time between RF samples

    # Generating the RF pulse
    rf_samples = 128
    magnitude, phase = pulse_designer("sinc", [rf_samples, 1])
    rf_duration_us = rf_samples * rf_dt_us
    # preparing the interleaved format for SDL
    interleaved_magnitude_and_phase = [] 
    for i in range(len(magnitude)):
        interleaved_magnitude_and_phase.append(magnitude[i])
        interleaved_magnitude_and_phase.append(phase[i])

    # Generating slice selection gradient
    gamma = 42.577e6  # Hz/T
    time_bw_product = 2.7
    BW = time_bw_product/(rf_duration_us*1e-6)  # RF bandwidth in Hz
    dz = sequence_data.infos.dz * 1e-3 # slice thickness in meters
    G_slice = BW / (gamma * dz)  # in T/m
    grad_slisel_amplitude = round(G_slice * 1e3, 2)  # convert to mT/m

    # the RF pulse starts and ends a ramp time from the ends of the gradient
    ramp = int(np.ceil(max(400, system.rf_dead_time_us,
                           system.rf_ringdown_time_us) / grt_us)) * grt_us
    plateau = int(np.ceil(rf_duration_us / grt_us)) * grt_us
    grad_slisel_waveform, amp, grad_slisel_ru_us, rd_us, pt_us = trap_grad(ramp, ramp, plateau, grt_us)

    # Generating slice refocusing gradient
    # slice_selection_half_area = (((ramp + plateau))/2)*grad_slisel_amplitude
    slice_selection_half_area = np.sum(grad_slisel_waveform)*grad_slisel_amplitude/2*grt_us  # take discretization into account
    grad_sliref_waveform, grad_sliref_amplitude, ru_us, rd_us, pt_us = ramp_sampled_trap_grad(slice_selection_half_area, system.gmax_mTm, system.slew_mTm_ms, grt_us)

    # Generating crusher gradients
    dephasing = 10 * np.pi
    crusher_gradient_area = (dephasing*1e3) / (2*np.pi*gamma*1e-6 * 5e-3)  # in mT/m/s
    grad_crush_waveform, grad_crush_amplitude, ru_us, rd_us, pt_us = ramp_sampled_trap_grad(crusher_gradient_area, system.gmax_mTm, system.slew_mTm_ms, grt_us)
    for i, value in enumerate(grad_crush_waveform[0]):
        grad_crush_waveform[0][i] = np.round(value, 4)  # rounding to 4 decimal places for mT/m

    ### Generating sequence instructions
    
    # Synchronizing with system
    # Object
    ttl_sync = Ttl(
        duration=grt_us,
        event="osc0")
    
    # Event
    sync_event = Sync(
        object="ttl",
        time=0)

    # Defining the gradient for slice selection excitation
    # Array
    grad_slisel = GradientTemplate(
        encoding="text",
        type="float",
        size=len(grad_slisel_waveform[0]),
        data=grad_slisel_waveform[0])

    # Object
    grad_slice_select = GradientObject(
        array="grad_slisel",
        duration=len(grad_slisel_waveform[0]) * grt_us,  
        tail=0,
        amplitude=grad_slisel_amplitude)
    
    # Event
    slice_gradient_event = Grad(
        axis="slice",
        object="grad_slice_select",
        time=0)
    
    # Defining the RF excitation pulse
    # Array
    rfpulse_array = GradientTemplate(
        encoding="text",
        type="complex_float",
        size=len(interleaved_magnitude_and_phase)/2,
        data=interleaved_magnitude_and_phase)  
    
    # Equation for frequency offset for slice selection
    equation_ref_freq_offset_slice_sel_rf_event = EquationRef(type = "equation",
                        equation = "equation_freq_offset_slice_sel_rf_event")
    equation_freq_offset_slice_sel_rf_event = Equation(equation = "int("+str(gamma) +\
                        "*" + str(dz) + "*(" +\
                        str(-(sequence_data.infos.slices/2))+\
                        "+ctr(2))*" +\
                        str(grad_slisel_amplitude)+"*1e-3)")
    
    # Object
    rfpulse = RfExcitation(
        array="rfpulse",
        duration=len(interleaved_magnitude_and_phase)/2 * rf_dt_us,
        initial_phase=0,
        freq_offset=equation_ref_freq_offset_slice_sel_rf_event,
        thickness=5,
        flipangle=90,
        purpose="excitation")
    
    # Event
    rf_event = Rf(
        object="rf_excitation",
        time=int(round((grad_slice_select.duration - rfpulse.duration)
                       / 2 / grt_us)) * grt_us,
        added_phase= AddedPhase(
            type="float",
            float=0))
    
    # Defining the gradient for slice selection refocusing
    # Array
    grad_sliref = GradientTemplate(
        encoding="text",
        type="float",
        size=len(grad_sliref_waveform[0]),
        data=grad_sliref_waveform[0])
    
    # Object
    grad_slice_select_refocusing = GradientObject(
        array="grad_sliref",  
        duration=len(grad_sliref_waveform[0]) * grt_us, 
        tail=0,
        amplitude=-grad_sliref_amplitude)

    # Event
    slice_refocus_gradient_event = Grad(
        axis="slice",
        object="grad_slice_select_refocusing",
        time=grad_slice_select.duration + grt_us)
    
    # Defining the gradient for slice selection refocus of se
    # Object
    grad_slice_select_refocus = GradientObject(
        array="grad_slisel",  
        duration=len(grad_slisel_waveform[0]) * grt_us, 
        tail=0,
        amplitude=grad_slisel_amplitude)
    
    # Event
    equation_ref_slice_ref_gradient_event = EquationRef(type = "equation",
                        equation = "equation_slice_ref_gradient_event")
    equation_slice_ref_gradient_event = Equation(equation = "set(TE)/2" + \
                        " - " + str(grad_slice_select_refocus.duration/2) + \
                        " + " + str(rfpulse.duration/2) + \
                        " + " + str(rf_event.time) + " + " + str(grt_us) + " ")
        
    slice_ref_gradient_event = Grad(
        axis="slice",
        object="grad_slice_select_refocus",
        time=equation_ref_slice_ref_gradient_event)
    
    # Defining the crusher gradients
    # Array
    grad_crush = GradientTemplate(
        encoding="text",
        type="float",
        size=len(grad_crush_waveform[0]),
        data=grad_crush_waveform[0])
    
    # Object
    grad_crusher = GradientObject(
        array="grad_crush",
        duration=len(grad_crush_waveform[0]) * grt_us, 
        tail=0,
        amplitude=grad_crush_amplitude)
    
    # Events
    equation_ref_crusher_gradient_event_s1 = EquationRef(type = "equation",
                        equation = "equation_crusher_gradient_event_s1")
    equation_crusher_gradient_event_s1 = Equation(equation = "set(TE)/2" + \
                        " - " + str(grad_slice_select_refocus.duration/2 + grad_crusher.duration) + \
                        " + " + str(rfpulse.duration/2) + \
                        " + " + str(rf_event.time) + " + " + str(grt_us) + " ")
    
    #start_time_crusher_gradient_event_s1 = TE/2 - (grad_slice_select_refocus.duration/2 + grad_crusher.duration) - 20
    crusher_gradient_event_s1 = Grad(
        axis="slice",
        object="grad_crusher",
        time=equation_ref_crusher_gradient_event_s1)
    crusher_gradient_event_r1 = Grad(   
        axis="read",
        object="grad_crusher",
        time=equation_ref_crusher_gradient_event_s1)
    crusher_gradient_event_p1 = Grad(   
        axis="phase",
        object="grad_crusher",
        time=equation_ref_crusher_gradient_event_s1)

    # Defining the RF refocusing pulse for se
    # Array
    rfpulse_refocusing_array = GradientTemplate(
        encoding="text",
        type="complex_float",
        size=len(interleaved_magnitude_and_phase)/2,
        data=interleaved_magnitude_and_phase)
    
    # Object
    rfpulse_refocusing = RfExcitation(
        array="rfpulse_refocusing",
        duration=len(interleaved_magnitude_and_phase)/2 * rf_dt_us, 
        initial_phase=0,
        freq_offset=equation_ref_freq_offset_slice_sel_rf_event,
        thickness=5,
        flipangle=180,
        purpose="refocusing")

    # Event 
    equation_ref_rf_ref_event= EquationRef(type = "equation",
                        equation = "equation_rf_ref_event") 
    equation_rf_ref_event = Equation(equation = "set(TE)/2" + \
                        " - " + str(rfpulse_refocusing.duration/2) + \
                        " + " + str(rfpulse.duration/2) + \
                        " + " + str(rf_event.time) + " + " + str(grt_us) + " ")
    rf_ref_event = Rf(
        object="rf_refocusing",
        time=equation_ref_rf_ref_event,
        added_phase= AddedPhase(
            type="float",
            float=0))
    
    # Defining the crusher gradients
    # Events
    equation_ref_crusher_gradient_event_s2 = EquationRef(type = "equation",
                       equation = "equation_crusher_gradient_event_s2")
    equation_crusher_gradient_event_s2 = Equation(equation = "set(TE)/2" + \
                       " + " + str(grad_slice_select_refocus.duration/2) + \
                       " + " + str(rfpulse.duration/2) + \
                       " + " + str(rf_event.time) + " + " + str(grt_us) + " ")
    crusher_gradient_event_s2 = Grad(
        axis="slice",
        object="grad_crusher",
        time=equation_ref_crusher_gradient_event_s2)
    crusher_gradient_event_r2 = Grad(
        axis="read",
        object="grad_crusher",
        time=equation_ref_crusher_gradient_event_s2)
    crusher_gradient_event_p2 = Grad(
        axis="phase",
        object="grad_crusher",
        time=equation_ref_crusher_gradient_event_s2)

    # Defining the echo time (TE) event
    equation_ref_te_event = EquationRef(type = "equation",
                        equation = "equation_te_event")
    equation_te_event = Equation(equation = "set(TE) " \
                        " + " + str(rfpulse.duration/2) + \
                        " + " + str(rf_event.time) + " + " + str(grt_us) + " ")
    te_event = Mark(time=equation_ref_te_event)
    
    
    # Defining the spoiler gradient
    # Object
    grad_spoiler = GradientObject(
        array="grad_crush",
        duration=len(grad_crush_waveform[0]) * grt_us, 
        tail=0,
        amplitude=grad_crush_amplitude)
    
    # Event
    # Note: the spoiler will be in a different block, the timing starts at 0.
    slice_spoiler_gradient_event = Grad(    
        axis="slice",
        object="grad_spoiler",
        time=0)

    
    # Defining the repetition time (TR) event
    #print("test " + str(TR - start_time_crusher_gradient_event_s1 - grad_crusher.duration))
    equation_ref_tr_event = EquationRef(type = "equation",
                        equation = "equation_tr_event")
    equation_tr_event = Equation(equation = "set(TR) - set(TE) " \
                        " - " + str(rfpulse.duration/2) + \
                        " - " + str(rf_event.time) + " - " + str(grt_us) + " ")
    tr_event = Mark(time=equation_ref_tr_event ) # - start_time_crusher_gradient_event_s1 - grad_crusher.duration)
    

    ## Adding objects to the sequence data
    sequence_data.objects.update({
        "rf_excitation": rfpulse,
        "rf_refocusing": rfpulse_refocusing,
        "grad_slice_select": grad_slice_select,
        "grad_slice_select_refocus": grad_slice_select_refocus,
        "grad_slice_select_refocusing": grad_slice_select_refocusing,
        "grad_crusher": grad_crusher,
        "grad_spoiler": grad_spoiler,
        "ttl": ttl_sync
    })

    ## Adding arrays to the sequence data
    sequence_data.arrays.update({
        "rfpulse":rfpulse_array,
        "rfpulse_refocusing":rfpulse_refocusing_array,
        "grad_slisel": grad_slisel,
        "grad_sliref": grad_sliref,
        "grad_crush": grad_crush
    })
    
    ## Building the sequence structure

    # Adding the main block (looping over slices) and the core blocks: 
    # block_phaseEncoding (looping over lines), and block_TR (defining the core 
    # part of the sequence)
    sequence_data.instructions.update({
        "main":{}, 
        "block_sliceEncoding":{},
        "block_phaseEncoding":{}, 
        "block_TR":{},
        "block_SE":{},
        "block_spoiler":{}
    })
    sequence_data.instructions["main"] = Instruction(
        print_counter="on",
        print_message="Running main loop",
        steps=[])
    sequence_data.instructions["block_sliceEncoding"] = Instruction(
        print_counter="on",
        print_message="Looping over slices",
        steps=[])
    sequence_data.instructions["block_phaseEncoding"] = Instruction(
        print_counter="on",
        print_message="Looping over lines",
        steps=[])
    sequence_data.instructions["block_TR"] = Instruction(
        print_counter="on",
        print_message="Running TR Loop",
        steps=[])
    sequence_data.instructions["block_SE"] = Instruction(
        print_counter="on",
        print_message="Performing SE excitation and refocusing",
        steps=[])
    sequence_data.instructions["block_spoiler"] = Instruction(
        print_counter="on",
        print_message="Applying spoilers and delay to TR",
        steps=[])
    
    # Creating loop structures
    main_loop = Loop(
        counter=1,
        range=1,
        steps=[RunBlock(
            action="run_block",
            block="block_sliceEncoding")])
    sequence_data.instructions["main"].steps.append(main_loop)
    slice_encoding_loop = Loop(
        counter=2,
        range=sequence_data.infos.slices,
        steps=[RunBlock(block="block_phaseEncoding")])
    sl_events = [
        Init(gradients="logical"),
        slice_encoding_loop,
        Submit()]
    sequence_data.instructions["block_sliceEncoding"].steps.extend(sl_events)
    phase_encoding_loop = Loop(
        counter=3,
        range=sequence_data.infos.pelines,
        steps=[RunBlock(block="block_TR")])
    pe_events = [
        Init(gradients="logical"),
        phase_encoding_loop,
        Submit()]
    sequence_data.instructions["block_phaseEncoding"].steps.extend(pe_events)
    spinech_events = [
        Init(gradients="logical"),
        RunBlock(block="block_SE"),
        RunBlock(block="block_spoiler"),
        Submit()]
    sequence_data.instructions["block_TR"].steps.extend(spinech_events)
   

    # Adding events to the TR block
    # List of events in the order they should be added to block_TR, this list
    # madatorily starts and ends with Init and Submit events
    se_events = [
        Init(gradients="logical"),
        sync_event,
        rf_event,
        rf_ref_event,
        slice_gradient_event,
        slice_refocus_gradient_event,
        slice_ref_gradient_event,
        crusher_gradient_event_s1,
        crusher_gradient_event_s2,
        crusher_gradient_event_r1,
        crusher_gradient_event_r2,
        crusher_gradient_event_p1,
        crusher_gradient_event_p2,
        te_event,
        Submit()
    ]
    sequence_data.instructions["block_SE"].steps.extend(se_events)

    spoiler_events = [
        Init(gradients="logical"),
        # phase_spoiler_gradient_event,
        slice_spoiler_gradient_event,
        # readout_spoiler_gradient_event,
        tr_event,
        Submit()
    ]
    sequence_data.instructions["block_spoiler"].steps.extend(spoiler_events)

    # Fillinf the equations section of the sequence data
    sequence_data.equations.update({
        "equation_crusher_gradient_event_s1": equation_crusher_gradient_event_s1,
        "equation_crusher_gradient_event_s2": equation_crusher_gradient_event_s2,
        "equation_te_event": equation_te_event,
        "equation_tr_event": equation_tr_event,
        "equation_rf_ref_event": equation_rf_ref_event,
        "equation_slice_ref_gradient_event": equation_slice_ref_gradient_event,
        "equation_freq_offset_slice_sel_rf_event": equation_freq_offset_slice_sel_rf_event
    })

    ## Adding the cartesian readout to the prepared sequence
    add_cartesian_readout(sequence_data, 
                          "block_TR", 
                          "block_SE", 
                          "block_spoiler", 
                          sequence_data.infos.fov,
                          sequence_data.infos.pelines,
                          system = system,
                          dt_us = dwell_time_us(bandwidth_per_pixel,
                                                sequence_data.infos.pelines,
                                                sequence_data.settings.readout_os))

    return sequence_data

se2dms = se2dms_generator()

### writing of json schema to SDL file with formatting options
## WARNING - The path needs to be adapted to your local implementation. 
with open('se2dms.mtrk', 'w') as sdlFileOut:
    options = jsbeautifier.default_options()
    options.indent_size = 4
    data_to_print = jsbeautifier.beautify(json.dumps(se2dms.model_dump(mode="json")), options)
    sdlFileOut.write(re.sub(r'}, {', '},\n            {', data_to_print)) #purely aesthetic 
