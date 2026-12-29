import sys
from pathlib import Path

# mtrk_designer_api, the folder above this one
sys.path.append(str(Path(__file__).resolve().parents[1]))

import ReadoutBlocks.readoutWaveformGenerator as rwg
# import readoutWaveformGenerator as rwg
import matplotlib.pyplot as plt
import numpy as np
import math
import os
from SDL_read_write.pydanticSDLHandler import *

def findMarkStep(base_sequence, blockName):
    mark_step = 0
    for stepIndex in range(0, len(base_sequence.instructions[blockName].steps)):
        if base_sequence.instructions[blockName].steps[stepIndex].action == "mark":
            mark_step = stepIndex

    return mark_step


def findStepList(steps, blockName):
    """
    The list of steps, at this level or inside a loop, which runs blockName.
    """
    if any(getattr(step, "block", None) == blockName for step in steps):
        return steps
    for step in steps:
        if step.action == "loop":
            found = findStepList(step.steps, blockName)
            if found is not None:
                return found
    return None


def insertRunBlock(base_sequence, insertion_block, previous_block, new_block):
    """
    Runs new_block after the last run of previous_block in insertion_block.
    """
    steps = findStepList(base_sequence.instructions[insertion_block].steps,
                         previous_block)
    if steps is None:
        raise ValueError(f"{previous_block} is not run in {insertion_block}")
    index = max(i for i, step in enumerate(steps)
                if getattr(step, "block", None) == previous_block)
    steps.insert(index + 1, RunBlock(action="run_block", block=new_block))


DEFAULT_DT_US = 10  # ADC dwell time [us] if no bandwidth is asked for


def grid_time_us(time_us, grt_us):
    # nearest point of the gradient raster (halves round up); plain int()
    # truncation of floating point times loses a whole grid step
    return int(np.floor(time_us / grt_us + 0.5 + 1e-6)) * grt_us


def dwell_time_us(bandwidth_per_pixel, n_samples, readout_os=2,
                  adc_raster_ns=100):
    """
    ADC dwell time [us], before oversampling, for a bandwidth per pixel [Hz],
    that is 1 / (n_samples * dwell). DEFAULT_DT_US if the bandwidth is None.

    The dwell time is rounded so that the oversampled dwell lies on the ADC
    raster (100 ns, the pypulseq default) and the ADC duration is a whole
    number of us, as stored in the file.
    """
    if bandwidth_per_pixel is None:
        return DEFAULT_DT_US
    if bandwidth_per_pixel <= 0:
        raise ValueError("bandwidth_per_pixel has to be positive")
    step_ns = math.lcm(adc_raster_ns * readout_os,
                       1000 // math.gcd(n_samples, 1000))
    dwell_ns = max(1, round(1e9 / (n_samples * bandwidth_per_pixel) / step_ns)) * step_ns
    actual = 1e9 / (n_samples * dwell_ns)
    if abs(actual - bandwidth_per_pixel) > 1e-6 * bandwidth_per_pixel:
        print(f"bandwidth per pixel: {actual:.2f} Hz instead of "
              f"{bandwidth_per_pixel} Hz (dwell time {dwell_ns/1000} us)")
    return dwell_ns / 1000


def adc_readout(n_samples, dt_us):
    return AdcReadout(duration = int(round(n_samples * dt_us)),
                      samples = int(n_samples),
                      dwelltime = int(round(dt_us * 1000)))  # in ns


def add_cartesian_readout(base_sequence, insertion_block, previous_block, next_block, fov, resolution,
                          system = None, dt_us = DEFAULT_DT_US):
    # fov [mm] and resolution are ordered (read, phase, slice) and take one number
    #   (square; 3D if infos.is3D), two (2D) or three (3D) numbers,
    #   see rwg.parse_cartesian_geometry
    # dt_us: ADC dwell time [us], before readout oversampling
    # system: System object with the hardware limits, base_sequence.system if None
    system = base_sequence.system if system is None else system
    dirx = 1 # x direction, -1 left to right, 1 right to left # Blocked to -1?
    diry = -1 # y direction, -1 posterior-anterior, 1 anterior-posterior
    dirz = -1 # z direction, -1 feet-head, 1 head-feet, for 3D
    
    _, matrix, is3D = rwg.parse_cartesian_geometry(fov, resolution, base_sequence.infos)

    ## Generating cartesian trajectory
    blocks, time_before_center, time_after_center = rwg.cartesian(fov, resolution, dt_us / 1e6, system, 
                                               base_sequence.infos, dirx, diry, dirz)
    
    ## Block durations on the gradient raster
    grt_us = system.grt_us
    before_center_us = grid_time_us(time_before_center * 1e3, grt_us)
    after_center_us = grid_time_us((time_before_center + time_after_center) * 1e3, grt_us) - before_center_us

    ## Ensuring TE is properly set
    # print("time_before_center ", time_before_center)
    if(type(base_sequence.instructions[previous_block].steps[findMarkStep(base_sequence, previous_block)].time) == EquationRef):
        base_sequence.equations[base_sequence.instructions[previous_block].steps[findMarkStep(base_sequence, previous_block)].time.equation].equation += str(-before_center_us)
    else:
        base_sequence.instructions[previous_block].steps[findMarkStep(base_sequence, previous_block)].time -= before_center_us
    
    ## Ensuring TR is properly set
    if next_block is None:
        print(f"no block with a mark after {previous_block}: "
              f"the readout adds {after_center_us} us to the sequence")
    elif(type(base_sequence.instructions[next_block].steps[findMarkStep(base_sequence, next_block)].time) == EquationRef):
        base_sequence.equations[base_sequence.instructions[next_block].steps[findMarkStep(base_sequence, next_block)].time.equation].equation += str(-after_center_us)
    else:
        base_sequence.instructions[next_block].steps[findMarkStep(base_sequence, next_block)].time -= after_center_us

    ## Finding insertion block
    for instruction in base_sequence.instructions.keys():
        if instruction == insertion_block:
            updated_insertion_block = insertion_block
            break
        else:
            updated_insertion_block = "main"
    if updated_insertion_block == "main":
        print("block not found: " + insertion_block + ". main block will be used instead.")
    insertion_block = updated_insertion_block
    if updated_insertion_block == "main":
        print("block not found: " + insertion_block + ". main block will be used instead.")
    insertion_block = updated_insertion_block

    ## Inserting block_cartesian after the previous block
    insertRunBlock(base_sequence, insertion_block, previous_block, "block_cartesian")

    ## Creating a main loop

    string_instructions = str(base_sequence.instructions)

    ## Counting the number of loops in the instructions to determine next counter
    start = 0
    counter_index = 1
    while True:
        start = string_instructions.find("Loop(", start)
        if start == -1:
            break
        counter_index += 1
        start += len("Loop(")  # Move past the last found word

    base_sequence.instructions.update({"block_cartesian" : {}})
    block = Instruction(print_counter = "on",
                        print_message = "Running cartesian readout",
                        steps = [])
    base_sequence.instructions["block_cartesian"].update(block)
    
    ## Initializing the main block
    init = Init(gradients="logical")
    base_sequence.instructions["block_cartesian"]["steps"].append(init)

    loop_iterations = blocks[0][0]
    block_index = 0
    for index in range(1, len(blocks[block_index])):
        ## Combined index to identify instructions, objects and arrays
        combined_index = str(block_index) + "_" + str(index) 
        ## Creating gradient events, along with their respective arrays and objects
        if blocks[block_index][index][2] == "read" or blocks[block_index][index][2] == "slice" or blocks[block_index][index][2] == "phase":
            ## Creating gradient arrays
            data = blocks[block_index][index][0]
            size = blocks[block_index][index][1]
            if blocks[block_index][index][0][-1] != 0.0:
                data = np.append(blocks[block_index][index][0], 0.0)
                size = blocks[block_index][index][1] + 1
            grad_array = GradientTemplate(encoding = "text", 
                                          type = "float",
                                          size = size,
                                          data = data)
            ## Checking if the array already exists in the arrays section
            if dict(grad_array) in base_sequence.arrays.values():
                array_name = [key for key, value in base_sequence.arrays.items() if value == dict(grad_array)][0] 
            else:
                array_name = "grad_array_" + combined_index
                base_sequence.arrays.update({array_name: {}})
                base_sequence.arrays[array_name].update(grad_array) 
            ## Creating gradient objects
            if type(blocks[block_index][index][3]) == str:
                amplitude = 1
            else:
                amplitude = blocks[block_index][index][3]
            grad_object = GradientObject(duration = blocks[block_index][index][1] * grt_us, 
                                         array = array_name, 
                                         tail = 0, 
                                         amplitude = amplitude)
            ## Checking if the gradient already exists in the gradients section
            if dict(grad_object) in base_sequence.objects.values():
                object_name = [key for key, value in base_sequence.objects.items() if value == dict(grad_object)][0] 
            else:
                object_name = "grad_object_" + combined_index
                base_sequence.objects.update({object_name: {}})
                base_sequence.objects[object_name].update(grad_object)   
            ## Creating gradient instructions
            if type(blocks[block_index][index][3]) == str:
                equationName = "equation_" + str(block_index) + "_" + str(index)
                variableAmplitude = EquationRef(type = "equation",
                                              equation = equationName)
                base_sequence.equations.update({equationName : {}})
                print("equation" + blocks[block_index][index][3])
                if is3D or base_sequence.infos.slices > 1:
                    equation = blocks[block_index][index][3].replace("counter3D", "ctr(2)").replace("counterPE", "ctr(3)") ## TO DO make counter variable
                else:
                    equation = blocks[block_index][index][3].replace("counterPE", "ctr(2)") ## TO DO make counter variable
                base_sequence.equations[equationName].update({"equation" : equation})
                gradient = GradWithAmplitude(axis = blocks[block_index][index][2], 
                                             object = object_name, 
                                             time = grid_time_us(blocks[block_index][index][4], grt_us),
                                             amplitude = variableAmplitude)
            else:
                gradient = Grad(axis = blocks[block_index][index][2], 
                                object = object_name, 
                                time = grid_time_us(blocks[block_index][index][4], grt_us))
            base_sequence.instructions["block_cartesian"]["steps"].append(gradient)    
        ## Creating ADC events, along with their respective objects       
        elif blocks[block_index][index][2] == "adc":
            ## Creating ADC objects
            adc_object = adc_readout(blocks[block_index][index][1], dt_us)
            ## Checking if the ADC object already exists in the objects section
            if dict(adc_object) in base_sequence.objects.values():
                object_name = [key for key, value in base_sequence.objects.items() if value == dict(adc_object)][0] 
            else:
                object_name = "adc_object_" + combined_index
                base_sequence.objects.update({object_name: {}})
                base_sequence.objects[object_name].update(adc_object)    
            ## Creating ADC instructions
            ## Warning, the mdh is not properly set for now.
            mdhOptionsDict = { "line": MdhOption(type = "counter", counter = block_index), 
                               "first_scan_slice": MdhOption(type = "counter", counter = block_index, target = 0),
                               "last_scan_slice": MdhOption(type = "counter", counter = block_index, target = matrix[1])}
            adc = Adc(object = object_name, 
                      time = grid_time_us(blocks[block_index][index][4], grt_us), 
                      frequency = 0, 
                      phase = 0, 
                      added_phase = AddedPhase(type = "float", 
                                               float = 0.0), 
                      mdh = mdhOptionsDict)
            base_sequence.instructions["block_cartesian"]["steps"].append(adc)

    ## Closing the main block
    submit =  Submit()
    base_sequence.instructions["block_cartesian"]["steps"].append(submit)

    return base_sequence

def add_radial_readout(base_sequence, insertion_block, previous_block, fov, resolution,
                       system = None, dt_us = DEFAULT_DT_US):
    system = base_sequence.system if system is None else system
    grt_us = system.grt_us
    dt = dt_us / 1e6  # ADC dwell time [s]
    n_spokes = resolution # Is that okay?
    theta = 111.25 * np.pi / 180 # golden angle in radians
    # theta = 2*np.pi/n_spokes # angle between spokes (use golden angle?)
    # print("theta ", theta)  # right unit?

    ## Generating radial trajectory
    blocks, time_before_center = rwg.radial(fov, n_spokes, theta, dt, system)

    ## Ensuring TE is properly set
    # print("time_before_center ", time_before_center) 
    if(type(base_sequence.instructions[previous_block].steps[findMarkStep(base_sequence, previous_block)].time) == EquationRef):
        base_sequence.equations[base_sequence.instructions[previous_block].steps[findMarkStep(base_sequence, previous_block)].time.equation].equation += str(-int(time_before_center * 1e3 / grt_us + 1e-6) * grt_us)
    else:
        base_sequence.instructions[previous_block].steps[findMarkStep(base_sequence, previous_block)].time -= int(time_before_center * 1e3 / grt_us + 1e-6) * grt_us
    
    ## Finding insertion block
    for instruction in base_sequence.instructions.keys():
        if instruction == insertion_block:
            updated_insertion_block = insertion_block
            break
        else:
            updated_insertion_block = "main"
    if updated_insertion_block == "main":
        print("block not found: " + insertion_block + ". main block will be used instead.")
    insertion_block = updated_insertion_block
    if updated_insertion_block == "main":
        print("block not found: " + insertion_block + ". main block will be used instead.")
    insertion_block = updated_insertion_block

    ## Inserting block_radial after the previous block
    insertRunBlock(base_sequence, insertion_block, previous_block, "block_radial")

    ## Creating a main loop

    string_instructions = str(base_sequence.instructions)

    ## Counting the number of loops in the instructions to determine next counter
    start = 0
    counter_index = 1
    while True:
        start = string_instructions.find("Loop(", start)
        if start == -1:
            break
        counter_index += 1
        start += len("Loop(")  # Move past the last found word

    base_sequence.instructions.update({"block_radial" : {}})
    block = Instruction(print_counter = "on",
                        print_message = "Running radial readout",
                        steps = [])
    base_sequence.instructions["block_radial"].update(block)
    
    ## Initializing the main block
    init = Init(gradients="logical")
    base_sequence.instructions["block_radial"]["steps"].append(init)

    loop_iterations = blocks[0][0]
    block_index = 0
    for index in range(1, len(blocks[block_index])):
        ## Combined index to identify instructions, objects and arrays
        combined_index = str(block_index) + "_" + str(index) 
        ## Creating gradient events, along with their respective arrays and objects
        if blocks[block_index][index][2] == "read" or blocks[block_index][index][2] == "slice" or blocks[block_index][index][2] == "phase":
            ## Creating gradient arrays
            data = blocks[block_index][index][0]
            size = blocks[block_index][index][1]
            if blocks[block_index][index][0][-1] != 0.0:
                data = np.append(blocks[block_index][index][0], 0.0)
                size = blocks[block_index][index][1] + 1
            grad_array = GradientTemplate(encoding = "text", 
                                          type = "float",
                                          size = size,
                                          data = data)
            ## Checking if the array already exists in the arrays section
            if dict(grad_array) in base_sequence.arrays.values():
                array_name = [key for key, value in base_sequence.arrays.items() if value == dict(grad_array)][0] 
            else:
                array_name = "grad_array_" + combined_index
                base_sequence.arrays.update({array_name: {}})
                base_sequence.arrays[array_name].update(grad_array) 
            ## Creating gradient objects
            if type(blocks[block_index][index][3]) == str:
                amplitude = 1
            else:
                amplitude = blocks[block_index][index][3]
            grad_object = GradientObject(duration = blocks[block_index][index][1] * grt_us, 
                                         array = array_name, 
                                         tail = 0, 
                                         amplitude = amplitude)
            ## Checking if the gradient already exists in the gradients section
            if dict(grad_object) in base_sequence.objects.values():
                object_name = [key for key, value in base_sequence.objects.items() if value == dict(grad_object)][0] 
            else:
                object_name = "grad_object_" + combined_index
                base_sequence.objects.update({object_name: {}})
                base_sequence.objects[object_name].update(grad_object)   
            ## Creating gradient instructions
            if type(blocks[block_index][index][3]) == str:
                equationName = "equation_" + str(block_index) + "_" + str(index)
                variableAmplitude = EquationRef(type = "equation",
                                              equation = equationName)
                base_sequence.equations.update({equationName : {}})
                equation = blocks[block_index][index][3].replace("counter2", "ctr(1)") ## TO DO make counter variable
                equation = blocks[block_index][index][3].replace("counter3", "ctr(2)") ## TO DO make counter variable
                base_sequence.equations[equationName].update({"equation" : equation})
                gradient = GradWithAmplitude(axis = blocks[block_index][index][2], 
                                             object = object_name, 
                                             time = grid_time_us(blocks[block_index][index][4], grt_us),
                                             amplitude = variableAmplitude)
            else:
                gradient = Grad(axis = blocks[block_index][index][2], 
                                object = object_name, 
                                time = grid_time_us(blocks[block_index][index][4], grt_us))
            base_sequence.instructions["block_radial"]["steps"].append(gradient)    
        ## Creating ADC events, along with their respective objects       
        elif blocks[block_index][index][2] == "adc":
            ## Creating ADC objects
            adc_object = adc_readout(blocks[block_index][index][1], dt_us)
            ## Checking if the ADC object already exists in the objects section
            if dict(adc_object) in base_sequence.objects.values():
                object_name = [key for key, value in base_sequence.objects.items() if value == dict(adc_object)][0] 
            else:
                object_name = "adc_object_" + combined_index
                base_sequence.objects.update({object_name: {}})
                base_sequence.objects[object_name].update(adc_object)    
            ## Creating ADC instructions
            mdhOptionsDict = { "line": MdhOption(type = "counter", counter = block_index), 
                               "first_scan_slice": MdhOption(type = "counter", counter = block_index, target = 0),
                               "last_scan_slice": MdhOption(type = "counter", counter = block_index, target = loop_iterations-1)}
            adc = Adc(object = object_name, 
                      time = grid_time_us(blocks[block_index][index][4], grt_us), 
                      frequency = 0, 
                      phase = 0, 
                      added_phase = AddedPhase(type = "float", 
                                               float = 0.0), 
                      mdh = mdhOptionsDict)
            base_sequence.instructions["block_radial"]["steps"].append(adc)

    ## Closing the main block
    submit =  Submit()
    base_sequence.instructions["block_radial"]["steps"].append(submit)

    return base_sequence

def add_spiral_readout(base_sequence, insertion_block, previous_block, fov, resolution,
                       system = None, dt_us = DEFAULT_DT_US):
    system = base_sequence.system if system is None else system
    grt_us = system.grt_us
    grt = grt_us / 1e6  # gradient raster time [s]

    ## Generating spiral trajectory
    blocks, time_before_center, spiral_array, k, t, s = rwg.spiral_arch(fov, resolution, grt, system)
    spiral_array = np.transpose(spiral_array)  # Transpose to get the correct shape
    
    ## Ensuring TE is properly set
    # print("time_before_center ", time_before_center) 
    if(type(base_sequence.instructions[previous_block].steps[findMarkStep(base_sequence, previous_block)].time) == EquationRef):
        base_sequence.equations[base_sequence.instructions[previous_block].steps[findMarkStep(base_sequence, previous_block)].time.equation].equation += str(-int(time_before_center * 1e3 / grt_us + 1e-6) * grt_us)
    else:
        base_sequence.instructions[previous_block].steps[findMarkStep(base_sequence, previous_block)].time -= int(time_before_center * 1e3 / grt_us + 1e-6) * grt_us

    ## Finding insertion block
    for instruction in base_sequence.instructions.keys():
        if instruction == insertion_block:
            updated_insertion_block = insertion_block
            break
        else:
            updated_insertion_block = "main"
    if updated_insertion_block == "main":
        print("block not found: " + insertion_block + ". main block will be used instead.")
    insertion_block = updated_insertion_block
    if updated_insertion_block == "main":
        print("block not found: " + insertion_block + ". main block will be used instead.")
    insertion_block = updated_insertion_block

    ## Inserting block_spiral after the previous block
    insertRunBlock(base_sequence, insertion_block, previous_block, "block_spiral")

    ## Creating a main loop

    string_instructions = str(base_sequence.instructions)

    ## Counting the number of loops in the instructions to determine next counter
    start = 0
    counter_index = 1
    while True:
        start = string_instructions.find("Loop(", start)
        if start == -1:
            break
        counter_index += 1
        start += len("Loop(")  # Move past the last found word

    base_sequence.instructions.update({"block_spiral" : {}})
    block = Instruction(print_counter = "on",
                        print_message = "Running spiral readout",
                        steps = [])
    base_sequence.instructions["block_spiral"].update(block)
    
    ## Initializing the main block
    init = Init(gradients="logical")
    base_sequence.instructions["block_spiral"]["steps"].append(init)

    loop_iterations = blocks[0][0]
    block_index = 0
    for index in range(1, len(blocks[block_index])):
        ## Combined index to identify instructions, objects and arrays
        combined_index = str(block_index) + "_" + str(index) 
        ## Creating gradient events, along with their respective arrays and objects
        if blocks[block_index][index][2] == "read" or blocks[block_index][index][2] == "slice" or blocks[block_index][index][2] == "phase":
            ## Creating gradient arrays
            data = blocks[block_index][index][0]
            size = blocks[block_index][index][1]
            if blocks[block_index][index][0][-1] != 0.0:
                data = np.append(blocks[block_index][index][0], 0.0)
                size = blocks[block_index][index][1] + 1
            grad_array = GradientTemplate(encoding = "text", 
                                          type = "float",
                                          size = size,
                                          data = data)
            ## Checking if the array already exists in the arrays section
            if dict(grad_array) in base_sequence.arrays.values():
                array_name = [key for key, value in base_sequence.arrays.items() if value == dict(grad_array)][0] 
            else:
                array_name = "grad_array_" + combined_index
                base_sequence.arrays.update({array_name: {}})
                base_sequence.arrays[array_name].update(grad_array) 
            ## Creating gradient objects
            grad_object = GradientObject(duration = blocks[block_index][index][1] * grt_us, 
                                         array = array_name, 
                                         tail = 0, 
                                         amplitude = blocks[block_index][index][3])
            ## Checking if the gradient already exists in the gradients section
            if dict(grad_object) in base_sequence.objects.values():
                object_name = [key for key, value in base_sequence.objects.items() if value == dict(grad_object)][0] 
            else:
                object_name = "grad_object_" + combined_index
                base_sequence.objects.update({object_name: {}})
                base_sequence.objects[object_name].update(grad_object)   
            ## Creating gradient instructions
            gradient = Grad(axis = blocks[block_index][index][2], 
                            object = object_name, 
                            time = grid_time_us(blocks[block_index][index][4], grt_us))
            base_sequence.instructions["block_spiral"]["steps"].append(gradient)    
        ## Creating ADC events, along with their respective objects       
        elif blocks[block_index][index][2] == "adc":
            ## Creating ADC objects
            adc_samples = int(blocks[block_index][index][1] * grt_us / dt_us + 1e-6)
            adc_dwell = int(round(dt_us * 1000))  # in ns
            ## Adjusting adc_samples and adc_dwell to fit the hardware requirements for Siemens
            while adc_samples >= 8000:
                adc_samples /= 2
                adc_samples = int(adc_samples)
                adc_dwell *= 2
            print("adc_samples ", adc_samples, " adc_dwell ", adc_dwell)

            adc_object = AdcReadout(duration = int(round(blocks[block_index][index][1] * grt_us)), 
                                    samples = adc_samples,
                                    dwelltime = adc_dwell)   
            ## Checking if the ADC object already exists in the objects section
            if dict(adc_object) in base_sequence.objects.values():
                object_name = [key for key, value in base_sequence.objects.items() if value == dict(adc_object)][0] 
            else:
                object_name = "adc_object_" + combined_index
                base_sequence.objects.update({object_name: {}})
                base_sequence.objects[object_name].update(adc_object)    
            ## Creating ADC instructions
            mdhOptionsDict = { "line": MdhOption(type = "counter", counter = block_index), 
                               "first_scan_slice": MdhOption(type = "counter", counter = block_index, target = 0),
                               "last_scan_slice": MdhOption(type = "counter", counter = block_index, target = loop_iterations-1)}
            adc = Adc(object = object_name, 
                      time = grid_time_us(blocks[block_index][index][4], grt_us), 
                      frequency = 0, 
                      phase = 0, 
                      added_phase = AddedPhase(type = "float", 
                                               float = 0.0), 
                      mdh = mdhOptionsDict)
            base_sequence.instructions["block_spiral"]["steps"].append(adc)

    ## Closing the main block
    submit =  Submit()
    base_sequence.instructions["block_spiral"]["steps"].append(submit)


    # ## Plot gradients
    # t = t*1e2
    # subplot, axis = plt.subplots(2, sharex=True)
    # subplot.suptitle("spiral trajectory")
    # axis[0].set_title("gy")
    # axis[0].plot(spiral_array[0])
    # axis[1].set_title("gx")
    # axis[1].plot(spiral_array[1])
    # # axis[2].set_title("gz")
    # # axis[2].plot(spiral_sequence[2])
    # # plt.plot(k[:, 0], k[:, 1], label='Spiral Trajectory')
    # plt.show()

    return base_sequence


def add_epi_readout(base_sequence, insertion_block, previous_block, fov, resolution,
                    system = None, dt_us = DEFAULT_DT_US):
    system = base_sequence.system if system is None else system
    grt_us = system.grt_us
    n = resolution # resolution (# of pixels (square). N = etl*nl, where etl = echo-train-len
        # and nl = # leaves (shots). nl default 1.)
    etl = resolution # echo train length
    offset = 0 # used for multi-shot EPI goes from 0 to #shots-1
    dirx = -1 # x direction of EPI -1 left to right, 1 right to left # Blocked to -1?
    diry = -1 # y direction of EPI -1 bottom-top, 1 top-bottom
    dt = dt_us / 1e6  # ADC dwell time [s]

    ## Generating EPI trajectory
    blocks, time_before_center = rwg.mtrk_epi(fov, n, etl, dt, system, offset, dirx, diry)

    ## Ensuring TE is properly set
    # print("time_before_center ", time_before_center)
    if(type(base_sequence.instructions[previous_block].steps[findMarkStep(base_sequence, previous_block)].time) == EquationRef):
        base_sequence.equations[base_sequence.instructions[previous_block].steps[findMarkStep(base_sequence, previous_block)].time.equation].equation += str(-int(time_before_center * 1e3 / grt_us + 1e-6) * grt_us)
    else:
        base_sequence.instructions[previous_block].steps[findMarkStep(base_sequence, previous_block)].time -= int(time_before_center * 1e3 / grt_us + 1e-6) * grt_us
    
    ## Finding insertion block
    for instruction in base_sequence.instructions.keys():
        if instruction == insertion_block:
            updated_insertion_block = insertion_block
            break
        else:
            updated_insertion_block = "main"
    if updated_insertion_block == "main":
        print("block not found: " + insertion_block + ". main block will be used instead.")
    insertion_block = updated_insertion_block
    if updated_insertion_block == "main":
        print("block not found: " + insertion_block + ". main block will be used instead.")
    insertion_block = updated_insertion_block

    ## Inserting block_epi after the previous block
    insertRunBlock(base_sequence, insertion_block, previous_block, "block_epi")

    ## Creating a main loop

    string_instructions = str(base_sequence.instructions)

    ## Counting the number of loops in the instructions to determine next counter
    start = 0
    counter_index = 1
    while True:
        start = string_instructions.find("Loop(", start)
        if start == -1:
            break
        counter_index += 1
        start += len("Loop(")  # Move past the last found word

    # epiLoop = Loop(counter = counter_index, range = 1, 
    #                 steps = [])
    # counter_index += 1
    base_sequence.instructions.update({"block_epi" : {}})
    block = Instruction(print_counter = "on",
                        print_message = "Running EPI echo train",
                        steps = [])
    base_sequence.instructions["block_epi"].update(block)
    # base_sequence.instructions["block_epi"]["steps"].append(epiLoop)
    
    ## Initializing the main block
    init = Init(gradients="logical")
    base_sequence.instructions["block_epi"]["steps"].append(init)

    ## Looping over blocks
    for block_index in range(0, len(blocks)):
        ## Creating loops (only if the iteration number is greater than 1)
        loop_iterations = blocks[block_index][0]
        block = Instruction(print_counter = "on",
                            print_message = "Running block " + str(block_index),
                            steps = [])
        
        base_sequence.instructions.update({"block_" + str(block_index) : {}})
        base_sequence.instructions["block_" + str(block_index)].update(block)
        if loop_iterations > 1:
            loop = Loop(counter = counter_index, 
                        range = loop_iterations, 
                        steps = [Step(action = "run_block", 
                                      block = "block_" + str(block_index))])
            counter_index += 1
            base_sequence.instructions["block_epi"]["steps"].append(loop)
        else:
            step = Step(action = "run_block", 
                        block = "block_" + str(block_index))
            base_sequence.instructions["block_epi"]["steps"].append(step)

        ## Initializing the block
        init = Init(gradients="logical")
        base_sequence.instructions["block_" + str(block_index)]["steps"].append(init)

        ## Looping over block instructions
        for index in range(1, len(blocks[block_index])):
            ## Combined index to identify instructions, objects and arrays
            combined_index = str(block_index) + "_" + str(index)

            ## Creating gradient events, along with their respective arrays and objects
            if blocks[block_index][index][2] == "read" or blocks[block_index][index][2] == "slice" or blocks[block_index][index][2] == "phase":
                ## Creating gradient arrays
                data = blocks[block_index][index][0]
                size = blocks[block_index][index][1]
                if blocks[block_index][index][0][-1] != 0.0:
                    data = np.append(blocks[block_index][index][0], 0.0)
                    size = blocks[block_index][index][1] + 1
                grad_array = GradientTemplate(encoding = "text", 
                                              type = "float",
                                              size = size,
                                              data = data)
                ## Checking if the array already exists in the arrays section
                if dict(grad_array) in base_sequence.arrays.values():
                    array_name = [key for key, value in base_sequence.arrays.items() if value == dict(grad_array)][0] 
                else:
                    array_name = "grad_array_" + combined_index
                    base_sequence.arrays.update({array_name: {}})
                    base_sequence.arrays[array_name].update(grad_array)

                ## Creating gradient objects
                grad_object = GradientObject(duration = blocks[block_index][index][1] * grt_us, 
                                             array = array_name, 
                                             tail = 0, 
                                             amplitude = blocks[block_index][index][3])
                ## Checking if the gradient already exists in the gradients section
                if dict(grad_object) in base_sequence.objects.values():
                    object_name = [key for key, value in base_sequence.objects.items() if value == dict(grad_object)][0] 
                else:
                    object_name = "grad_object_" + combined_index
                    base_sequence.objects.update({object_name: {}})
                    base_sequence.objects[object_name].update(grad_object)

                ## Creating gradient instructions
                gradient = Grad(axis = blocks[block_index][index][2], 
                                object = object_name, 
                                time = grid_time_us(blocks[block_index][index][4], grt_us))
                base_sequence.instructions["block_" + str(block_index)]["steps"].append(gradient)

            ## Creating ADC events, along with their respective objects       
            elif blocks[block_index][index][2] == "adc":
                ## Creating ADC objects
                adc_object = adc_readout(blocks[block_index][index][1], dt_us)

                ## Checking if the ADC object already exists in the objects section
                if dict(adc_object) in base_sequence.objects.values():
                    object_name = [key for key, value in base_sequence.objects.items() if value == dict(adc_object)][0] 
                else:
                    object_name = "adc_object_" + combined_index
                    base_sequence.objects.update({object_name: {}})
                    base_sequence.objects[object_name].update(adc_object)

                ## Creating ADC instructions
                mdhOptionsDict = { "line": MdhOption(type = "counter", counter = block_index), 
                                   "first_scan_slice": MdhOption(type = "counter", counter = block_index, target = 0),
                                   "last_scan_slice": MdhOption(type = "counter", counter = block_index, target = loop_iterations-1)}
                adc = Adc(object = object_name, 
                          time = grid_time_us(blocks[block_index][index][4], grt_us), 
                          frequency = 0, 
                          phase = 0, 
                          added_phase = AddedPhase(type = "float", 
                                                   float = 0.0), 
                          mdh = mdhOptionsDict)
                base_sequence.instructions["block_" + str(block_index)]["steps"].append(adc)
        
        ## Closing the block
        submit =  Submit()
        base_sequence.instructions["block_" + str(block_index)]["steps"].append(submit)

    ## Closing the main block
    submit =  Submit()
    base_sequence.instructions["block_epi"]["steps"].append(submit)

    return base_sequence

# def block_duration(base_sequence, block):
#     for variable in base_sequence.settings:
#         print("Variable :", variable)
#     latest_start_time = 0
#     for step in block.steps:
#         if type(step.time) == EquationRef:
#             step_time = eval(base_sequence.equations[step.time.equation].equation)
#         else:
#             step_time = step.time
        
#         if step.action == "grad":
#             if step_time > latest_start_time:
#                 latest_start_time = step_time

#     longest_duration = 0
#     for step in block.steps:
#         if type(step.time) == EquationRef:
#             step_time = eval(base_sequence.equations[step.time.equation].equation)
#         else:
#             step_time = step.time
#         if step.action == "grad" and step_time == latest_start_time:
#             if base_sequence.objects[step.object].duration > longest_duration:
#                 longest_duration = base_sequence.objects[step.object].duration

#     return latest_start_time + longest_duration

