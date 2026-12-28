################################################################################
### mtrk project - Pypulseq-based conversion tool from SDL to Pulseq.        ###
### Version 0.1.1                                                            ###
### Anais Artiges and the mtrk project team at NYU - 04/29/2024              ###
################################################################################

import numpy as np
import re
import math 
import pypulseq
import json
import copy
from types import SimpleNamespace
from SDL_read_write.pydanticSDLHandler import *

## Name of the file to convert from mtrk to Pulseq format
#fileToConvert = 'C:/Users/artiga02/Downloads/output_sdl_file_radial.mtrk'
#outputFile = 'C:/Users/artiga02/Downloads/output_sdl_file_radial.seq'

def mtrkToPulseqConverter(fileToConvert = "test.mtrk", outputFile = "test.seq",
                          plot = True):
    """
    Converts the given sequence data to a Pulseq format.

    Args:
        sequence_data (dict): The sequence data to be converted.
        plot (bool): Whether to show the sequence plot.

    Returns:
        list: violations of the limits in the "system" section, as text.
    """
    print("Converting mtrk to Pulseq format")
    print("mtrk file to convert: ", fileToConvert)
    print("Pulseq file to create: ", outputFile)

    with open(fileToConvert) as sdlFile:
        sdlData = json.load(sdlFile)
        sequence_data = PulseSequence(**sdlData)

    return fillSequence(sequence_data, 
                 plot=plot, 
                 write_seq=True,
                 seq_filename=outputFile)

def rasters(limits):
    """
    The raster times of the "system" section, as arguments for pypulseq.Opts.
    The RF raster stays at the pypulseq default of 1 us: it is the grid for RF
    and ADC timing, not the spacing of the RF samples (rf_dt_us).
    """
    return dict(grad_raster_time = limits.grt_us*1e-6,
                block_duration_raster = limits.grt_us*1e-6)

def fillSequence(sequence_data, 
                 plot: bool, 
                 write_seq: bool, 
                 seq_filename: str = "test.seq"):
    """
    Fills the sequence object with instructions and parameters based on the given sequence data.

    Args:
        sequence_data: The sequence data containing instructions and parameters.
        plot: A boolean indicating whether to plot the sequence.
        write_seq: A boolean indicating whether to write the sequence in Pulseq .seq format.
        seq_filename: The filename to use when writing the sequence in Pulseq .seq format.

    Returns:
        list: violations of the limits in the "system" section, as text.
    """

    ############################################################################
    ## Creating new sequence object and system specifications
    ############################################################################

    # the sequence object gets the limits of the "system" section of the file
    limits = sequence_data.system
    seq = pypulseq.Sequence(system=pypulseq.Opts(
                        max_grad = limits.gmax_mTm,
                        grad_unit = "mT/m",
                        max_slew = limits.slew_mTm_ms,
                        slew_unit = "T/m/s",
                        rf_ringdown_time = limits.rf_ringdown_time_us*1e-6,
                        rf_dead_time = limits.rf_dead_time_us*1e-6,
                        adc_dead_time = limits.adc_dead_time_us*1e-6,
                        B0 = limits.b0_T,
                        **rasters(limits)))
    source = "from the file" if "system" in sequence_data.model_fields_set \
             else "defaults, the file has no system section"
    print(f"System limits ({source}): {limits}")

    # Unlimited on purpose: only used to BUILD events, so that pypulseq neither
    # aborts on a violation nor shifts timing. The limits of the file are checked
    # in SequenceWalker.
    event_opts = pypulseq.Opts(max_grad = 1e9,
                               grad_unit = "mT/m",
                               max_slew = 1e9,
                               slew_unit = "T/m/s",
                               rf_ringdown_time = 0,
                               rf_dead_time = 0,
                               adc_dead_time = 0,
                               B0 = limits.b0_T,
                               **rasters(limits))

    ############################################################################
    ## Creating sequence structure from the SDL file
    ############################################################################

    walker = SequenceWalker(sequence_data, seq, event_opts)
    walker.run()
    violations = walker.report()
    
    ############################################################################
    ## Checking timing
    ############################################################################

    ok, error_report = seq.check_timing()
    if ok:
        print("Timing check passed successfully")
    else:
        print(f"Timing check failed with {len(error_report)} errors, "
              "the first of them:")
        [print(e) for e in error_report[:5]]
    
    ############################################################################
    ## Plotting and reporting
    ############################################################################
    if plot:
        seq.plot()
   
    # seq.calculate_kspace()

    # Very optional slow step, but useful for testing during development e.g. 
    # for the real TE, TR or for staying within slew-rate limits
    # rep = seq.test_report()
    # print(rep)

    ############################################################################
    ## Writitng the sequence in Pulseq .seq format
    ############################################################################

    # infos.fov is one number (square) or [read, phase(, slice)] in mm
    infos = sequence_data.infos
    fovs = infos.fov if isinstance(infos.fov, list) else [infos.fov, infos.fov]
    fov_x, fov_y = fovs[0]*1e-3, fovs[1]*1e-3
    if infos.is3D:
        # the encoded volume, including any slice oversampling
        fov_z = (fovs[2] if len(fovs) > 2 else infos.slices*infos.dz)*1e-3
    else:
        slice_thickness = next((o.thickness*1e-3
                        for o in sequence_data.objects.values()
                        if o.type == "rf"
                        and getattr(o, "purpose", "") == "excitation"), 0)
        if (slice_thickness == 0):
            slice_thickness = float(infos.dz)*1e-3
        fov_z = slice_thickness*infos.slices
    if write_seq:
        # Prepare the sequence output for the scanner
        seq.set_definition(key="FOV", value=[fov_x, fov_y, fov_z])
        seq.set_definition(key="Name", value=sequence_data.infos.seqstring)
        seq.set_definition(key="EPI", value=1)
        seq.set_definition(key="RadiofrequencyRasterTime", value=seq.system.rf_raster_time)
        seq.set_definition(key="GradientRasterTime", value=limits.grt_us*1e-6)
        # seq.set_definition(key="AdcRasterTime", value=seq.adc_raster_time)

        seq.write(seq_filename)

    return violations

################################################################################
## Functions to convert from SDL to Pulseq
################################################################################

class SequenceWalker:
    """
    Executes the instructions step by step, in the order in which they are
    written, to any nesting depth. The events between "init" and "submit" form
    one table, which is converted to Pulseq blocks when it is submitted.
    """

    def __init__(self, sequence_data, seq, event_opts):
        self.sequence_data = sequence_data
        self.seq = seq
        self.event_opts = event_opts
        self.counters = {}     # loop counter values, by counter number
        self.table = []        # event steps waiting for "submit"
        self.rf_phase = 0      # RF spoiling phase [deg]
        self.rf_inc = 0        # RF spoiling accumulated increment [deg]
        self.event_cache = {}
        self.violations = {}   # (kind, name) -> [number of times, worst value]

    def add_violation(self, kind, name, value, worst=max):
        count, previous = self.violations.get((kind, name), [0, value])
        self.violations[(kind, name)] = [count + 1, worst(previous, value)]

    def report(self):
        """
        Prints and returns the violations of the limits in the "system" section.
        """
        limits = self.sequence_data.system
        texts = {
            "gmax": ("gradient amplitude on axis {}: up to {:.1f} mT/m, "
                     "gmax_mTm is {}", limits.gmax_mTm),
            "slew": ("slew rate on axis {}: up to {:.1f} mT/m/ms, "
                     "slew_mTm_ms is {}", limits.slew_mTm_ms),
            "rf_dead": ("{} starts {:.0f} us into its block, "
                        "rf_dead_time_us is {}", limits.rf_dead_time_us),
            "rf_ringdown": ("{} is followed by {:.0f} us, "
                        "rf_ringdown_time_us is {}", limits.rf_ringdown_time_us),
            "adc_dead_before": ("{} starts {:.0f} us into its block, "
                        "adc_dead_time_us is {}", limits.adc_dead_time_us),
            "adc_dead_after": ("{} is followed by {:.0f} us, "
                        "adc_dead_time_us is {}", limits.adc_dead_time_us)}
        lines = []
        for (kind, name), (count, value) in self.violations.items():
            text, limit = texts[kind]
            lines.append(text.format(name, value, limit) + f" ({count} times)")
        if lines:
            print("System limits violated (the file is converted as written):")
            [print("  " + line) for line in lines]
        else:
            print("No violations of the system limits")
        return lines

    def run(self):
        self.walk(self.sequence_data.instructions["main"].steps)
        self.submit()  # events that were not submitted explicitly

    def walk(self, steps):
        for step in steps:
            match step.action:
                case "loop":
                    for index in range(step.range):
                        self.counters[step.counter] = index
                        self.walk(step.steps)
                case "run_block":
                    block = self.sequence_data.instructions[step.block]
                    # blocks added by the readout generator can be plain dicts
                    self.walk(dict(block)["steps"])
                case "init" | "submit":
                    self.submit()
                case "calc":
                    if step.type == "float_rfspoil":
                        self.rf_inc = (self.rf_inc + step.increment) % 360
                        self.rf_phase = (self.rf_phase + self.rf_inc) % 360
                case "rf" | "grad" | "adc" | "mark" | "sync":
                    self.table.append(step)

    def events_of_table(self):
        """
        Pulseq events of the current table. A table is executed many times, so
        the events are only built once.
        """
        key = tuple(id(step) for step in self.table)
        if key not in self.event_cache:
            self.event_cache[key] = extractStepInformation(
                                sequence_data = self.sequence_data,
                                currentBlock = SimpleNamespace(steps=self.table),
                                event_opts = self.event_opts,
                                loopCountersList = [],
                                variables = self.sequence_data.settings,
                                seq = self.seq)
        return self.event_cache[key]

    def evaluate(self, equationString):
        """
        Value of an equation for the settings and the current loop counters.
        """
        equationString = re.sub(r'set\((\w+)\)',
                lambda m: str(self.sequence_data.settings.get(m.group(1))),
                equationString)
        equationString = re.sub(r'ctr\((\d+)\)',
                lambda m: str(self.counters.get(int(m.group(1)), 0)),
                equationString)
        equationString = equationString.replace("cos", "np.cos")
        equationString = equationString.replace("sin", "np.sin")
        return eval(equationString)

    def value(self, entry):
        """
        An entry which is either a number or a reference to an equation.
        Objects read from a file hold the reference as a dictionary, objects
        made by a generator as an EquationRef.
        """
        if isinstance(entry, dict):
            entry = EquationRef(**entry)
        if isinstance(entry, EquationRef):
            return self.evaluate(
                    self.sequence_data.equations[entry.equation].equation)
        # form fields of the GUI can end up as text in a file
        return float(entry or 0) if entry is None or isinstance(entry, str) \
                                                                    else entry

    def set_offsets(self, event, step):
        """
        Frequency and phase offsets of an RF or ADC event, including the RF
        spoiling phase.
        """
        if event.type == "rf":
            frequency = self.value(getattr(
                    self.sequence_data.objects[step.object], "freq_offset", 0))
            phase = event.phase_offset
            if event.use in ("excitation", "refocusing"):
                # RF spoiling comes on top of the initial_phase of the pulse
                phase += self.rf_phase / 180 * np.pi
            # the phase ramp of the frequency offset starts with the pulse; it
            # is taken out again at the center, where the phase is defined
            phase -= 2 * np.pi * frequency * event.shape_dur / 2
        else:
            # ADC values apply from its start, as on the scanner
            given = step.model_fields_set
            frequency = self.value(step.frequency) \
                        if "frequency" in given else 0
            phase = self.value(step.phase) if "phase" in given else 0
            phase = (phase + self.rf_phase) / 180 * np.pi
        event.freq_offset = frequency
        event.phase_offset = phase % (2 * np.pi)

    def submit(self):
        if not self.table:
            return
        events, _, equations, variableEvents, _, blockList, deadTimes, \
                                    offsetSteps = self.events_of_table()
        for kind, name, value in deadTimes:
            self.add_violation(kind, name, value, worst=min)
        self.table = []
        originals = events
        events = [copy.copy(event) for event in originals]
        position = {id(event): index for index, event in enumerate(originals)}

        # gradients with an amplitude equation, for the current loop counters
        for equationString, original in zip(equations, variableEvents):
            gyromagneticRatio = 42577 # Hz/T converting mT/m to Hz/m
            amplitude = self.evaluate(equationString)*gyromagneticRatio
            events[position[id(original)]].waveform = amplitude*original.waveform

        for blockIndices in blockList:
            listToAdd = []
            for index in blockIndices:
                event = events[index]
                if event.type in ("rf", "adc"):
                    self.set_offsets(event, offsetSteps[index])
                listToAdd.append(event)
            listToAdd = self.join_gradients(listToAdd)
            self.check_gradients(listToAdd)
            self.seq.add_block(*listToAdd)

    def check_gradients(self, events):
        """
        Amplitude and slew rate of the gradients as they are played out.
        """
        limits = self.sequence_data.system
        gyromagneticRatio = 42577 # Hz/T converting mT/m to Hz/m
        for event in events:
            if event.type != "grad":
                continue
            waveform = event.waveform / gyromagneticRatio # mT/m
            amplitude = np.max(np.abs(waveform))
            # a gradient starts from zero and returns to zero
            steps = np.diff(np.concatenate(([0], waveform, [0])))
            slew = np.max(np.abs(steps)) / self.event_opts.grad_raster_time * 1e-3
            if amplitude > limits.gmax_mTm * 1.001:
                self.add_violation("gmax", event.channel, amplitude)
            if slew > limits.slew_mTm_ms * 1.001:
                self.add_violation("slew", event.channel, slew)

    def join_gradients(self, events):
        """
        A Pulseq block holds one gradient per axis. Gradients which follow each
        other on an axis within one block are joined into one waveform.
        """
        raster = self.event_opts.grad_raster_time
        joined = [event for event in events if event.type != "grad"]
        for channel in ("x", "y", "z"):
            grads = sorted((event for event in events
                            if event.type == "grad" and event.channel == channel),
                           key=lambda event: event.delay)
            if len(grads) < 2:
                joined.extend(grads)
                continue
            offsets = [round((g.delay - grads[0].delay) / raster) for g in grads]
            waveform = np.zeros(offsets[-1] + len(grads[-1].waveform))
            end = 0
            for offset, grad in zip(offsets, grads):
                if offset < end:
                    raise ValueError(f"gradients overlap on axis {channel}")
                end = offset + len(grad.waveform)
                waveform[offset:end] = grad.waveform
            merged = copy.copy(grads[0])
            merged.waveform = waveform
            merged.tt = (np.arange(len(waveform)) + 0.5) * raster
            merged.shape_dur = len(waveform) * raster
            merged.last = grads[-1].last
            merged.area = waveform.sum() * raster
            joined.append(merged)
        return joined


def extractStepInformation(sequence_data, currentBlock, event_opts, 
                           loopCountersList, variables, seq):
    """
    Extracts step information from the given sequence data and current block.

    Args:
        sequence_data (SequenceData): The sequence data object containing the sequence information.
        currentBlock (Block): The current block object.
        event_opts (Opts): unrestricted pypulseq options for building events.
        loopCountersList (list): The list of loop counters.
        seq (Sequence): The sequence object.

    Returns:
        list: A list containing the extracted step information, including event list, RF spoiling list,
              equations list, variable events list, RF spoiling increment, and event index block list.
    """
    eventList = []
    rfSpoilingList = []
    allEquationsList = []
    variableEventsList = []
    timingList = []
    offsetSteps = {}   # steps of the RF and ADC events, by event index
    rfSpoilingInc = 0
    rfSpoilingFlag = False
    os_factor = sequence_data.settings.readout_os
    for stepIndex in range(0, len(currentBlock.steps)):
        if "time" in dict(currentBlock.steps[stepIndex]):
            if type(currentBlock.steps[stepIndex].time) == EquationRef:
                equationName = currentBlock.steps[stepIndex].time.equation
                equationString = sequence_data.equations[equationName].equation
                equationString = re.sub(r'set\((\w+)\)',
                       lambda m: str(int(getattr(variables, m.group(1), f"<missing:{m.group(1)}>"))),
                       equationString)
                equationString = equationString.replace("cos",
                                                        "np.cos")
                equationString = equationString.replace("sin",
                                                        "np.sin")
                delay = eval(equationString)
            else:
                delay = currentBlock.steps[stepIndex].time
        if "object" in dict(currentBlock.steps[stepIndex]):
            currentObject = sequence_data.objects[
                                           currentBlock.steps[stepIndex].object]
            if "array" in dict(currentObject):
                currentArray = sequence_data.arrays[currentObject.array]
        match currentBlock.steps[stepIndex].action:
            case "loop":
                loopCounter = currentBlock.steps[stepIndex].counter
                loopRange = currentBlock.steps[stepIndex].range
                loopStepInfoList = \
                        extractStepInformation(
                                   sequence_data = sequence_data, 
                                   currentBlock = currentBlock.steps[stepIndex], 
                                   event_opts = event_opts,
                                   loopCountersList = loopCountersList,
                                   variables = variables,
                                   seq = seq)
                loopEvent = ["loop", loopCounter, loopRange, loopStepInfoList]
                eventList.append(loopEvent)

            case "run_block":
                blockToRun = str(currentBlock.steps[stepIndex].block)
                blockStepInfoList = \
                        extractStepInformation(
                                   sequence_data = sequence_data, 
                                   currentBlock = sequence_data.instructions[currentBlock.steps[stepIndex].block], 
                                   event_opts = event_opts,
                                   loopCountersList = loopCountersList,
                                   variables = variables,
                                   seq = seq)
                eventList.append(["run_block", blockToRun, blockStepInfoList])

            case "calc":
                if currentBlock.steps[stepIndex].type == "float_rfspoil":
                    rfSpoilingFlag = True 
                    rfSpoilingInc = currentBlock.steps[stepIndex].increment 

            case "sync":
                pass

            case "rf":
                alpha = currentObject.flipangle
                sliceThickness = currentObject.thickness*1e-3
                # degrees in the mtrk file, radians in pypulseq
                phaseOffset = currentObject.initial_phase * math.pi / 180
                # the array holds (magnitude, phase [rad]) pairs
                rfData = np.array(currentArray.data)
                rfSignalArray = rfData[0::2] * np.exp(1j * rfData[1::2])
                rfDwellTime = currentObject.duration / currentArray.size
                ## TO DO make the time bandwidth product flexible
                timeBwProduct = 2.7
                # timeBwProduct = currentObject.time_bandwidth_product
                rfBandwidth = timeBwProduct / currentObject.duration*1e6
                ## TO DO verify the bandwidth value
                rfEvent = pypulseq.make_arbitrary_rf(
                                signal = rfSignalArray,
                                flip_angle = alpha * math.pi / 180,
                                bandwidth = rfBandwidth, 
                                delay = delay*1e-6,
                                dwell = rfDwellTime*1e-6, 
                                no_signal_scaling = False,
                                max_grad = 0,
                                max_slew = 0,
                                phase_offset = phaseOffset,
                                return_gz = False,
                                slice_thickness = sliceThickness,
                                system = event_opts,
                                time_bw_product = timeBwProduct,
                                use = currentObject.purpose)
                eventList.append(rfEvent)
                if rfSpoilingFlag == True and \
                   currentObject.purpose == "excitation":
                    rfSpoilingList.append(eventList.index(rfEvent))

            case "grad":
                variableAmplitudeFlag = False
                gradientArray = []
                gyromagneticRatio = 42.577*1e6 # Hz/T converting mT/m to Hz/m
                gradientAmplitude = currentObject.amplitude*gyromagneticRatio*1e-3
                if "amplitude" in dict(currentBlock.steps[stepIndex]):
                    if currentBlock.steps[stepIndex].amplitude == "flip":
                        gradientAmplitude = -gradientAmplitude
                    else: 
                        equationName = \
                            currentBlock.steps[stepIndex].amplitude.equation
                        equationString = \
                            sequence_data.equations[equationName].equation                      
                        gradientAmplitude = 1
                        allEquationsList.append(equationString)
                        variableAmplitudeFlag = True
                ## TO DO avoid the name dependency
                for value in currentArray.data:
                    gradientArray.append(gradientAmplitude * value)
                gradientAxis = ""
                if currentBlock.steps[stepIndex].axis == "slice":
                    gradientAxis = 'z'
                elif currentBlock.steps[stepIndex].axis == "read":
                    gradientAxis = 'x'
                elif currentBlock.steps[stepIndex].axis == "phase":
                    gradientAxis = 'y'
                else:
                    print(str(currentBlock.steps[stepIndex].axis) + \
                          "is not a valid axis name.")
                start_time = delay*1e-6
                # print("max slew rate: ", event_opts.max_slew)
                # print("    slew rate: ", max(abs(np.squeeze(np.subtract(gradientArray[1:], gradientArray[:-1]) / event_opts.grad_raster_time))))
                gradientEvent = pypulseq.make_arbitrary_grad(
                                channel = gradientAxis,
                                waveform = np.array(gradientArray),
                                first = 0,
                                last = 0,
                                delay = start_time,
                                system = event_opts)
                eventList.append(gradientEvent)
                if variableAmplitudeFlag == True:
                    variableEventsList.append(gradientEvent)

            case "adc":
                adc_delay = delay
                adcSamples = currentObject.samples * os_factor
                # duration is in whole us; the dwell time (in ns, without
                # oversampling) is exact if the two agree
                adcDuration = currentObject.duration*1e-6
                exactDuration = currentObject.samples * currentObject.dwelltime*1e-9
                if abs(exactDuration - adcDuration) < 1e-6:
                    adcDuration = exactDuration
                adcEvent = pypulseq.make_adc(
                                        num_samples = adcSamples, 
                                        duration = adcDuration, 
                                        delay = adc_delay*1e-6, 
                                        system = event_opts)
                eventList.append(adcEvent)
                if rfSpoilingFlag == True:
                    rfSpoilingList.append(eventList.index(adcEvent))
            case "mark":
                eventList.append(pypulseq.make_delay(
                                       delay*1e-6))
                
        if currentBlock.steps[stepIndex].action in ("rf", "adc"):
            offsetSteps[len(eventList) - 1] = currentBlock.steps[stepIndex]

        if "object" in dict(currentBlock.steps[stepIndex]) or\
            currentBlock.steps[stepIndex].action == "mark":
            if currentBlock.steps[stepIndex].action == "sync":
                pass
            elif currentBlock.steps[stepIndex].action == "mark": 
                startTime = delay
                endTime = delay
                timingList.append([startTime, endTime])  
            else:
                startTime = delay
                endTime = startTime + currentObject.duration
                timingList.append([startTime, endTime])

    if len(rfSpoilingList) != 2 and len(rfSpoilingList) != 0:
        ## TO DO see if there can be other cases
        print("ERROR in Rf Spoiling")

    ## Grouping the events into Pulseq blocks. Events which overlap, directly or
    ## through other events, go into the same block, as do gradients which
    ## continue each other. Marks are not events of a block, they only set the
    ## earliest time at which the table can end.
    eventSignatureList = []
    tableEnd = 0
    for eventIndex in range(0, len(eventList)):
        if type(eventList[eventIndex]) != list:
            eventStartTime, eventEndTime = timingList[eventIndex]
            if eventList[eventIndex].type != "delay":
                eventList[eventIndex].delay = eventStartTime*1e-6
                eventEndTime = round(
                    pypulseq.calc_duration(eventList[eventIndex])*1e6, 3)
            tableEnd = max(tableEnd, eventEndTime)
            if eventList[eventIndex].type != "delay":
                eventSignatureList.append(
                                [eventIndex, eventStartTime, eventEndTime])
    eventSignatureList = sorted(eventSignatureList, key=lambda x: x[1])

    eventIndexBlockList = []
    blockStartTimes = []
    groupEndTime = 0
    for eventIndex, eventStartTime, eventEndTime in eventSignatureList:
        event = eventList[eventIndex]
        continued = eventIndexBlockList and event.type == "grad" and any(
            other.type == "grad" and other.channel == event.channel
            and abs(timingList[i][0] + other.shape_dur*1e6 - eventStartTime) < 1e-3
            and (other.waveform[-1] != 0 or event.waveform[0] != 0)
            for i in eventIndexBlockList[-1] for other in [eventList[i]])
        if not eventIndexBlockList or \
           (eventStartTime >= groupEndTime and not continued):
            eventIndexBlockList.append([])
            blockStartTimes.append(eventStartTime)
        eventIndexBlockList[-1].append(eventIndex)
        groupEndTime = max(groupEndTime, eventEndTime)

    ## Delays are relative to the start of the block, that is to all the time
    ## which the previous blocks of this table have taken
    elapsed = 0
    deadTimes = []  # violations: (kind, object name, available time [us])
    limits = sequence_data.system
    for blockNumber, blockList in enumerate(eventIndexBlockList):
        for eventIndex in blockList:
            delay = round(timingList[eventIndex][0]*1e-6 - elapsed, 9)
            if delay < 0:
                raise ValueError(f"event at {timingList[eventIndex][0]} us "
                                 "starts before the previous block has ended")
            eventList[eventIndex].delay = delay
        duration = pypulseq.calc_duration(*[eventList[i] for i in blockList])

        # RF ringdown and ADC dead time lengthen the block, as far as this does
        # not move the events which follow
        if blockNumber + 1 < len(eventIndexBlockList):
            nextStart = timingList[eventIndexBlockList[blockNumber+1][0]][0]
        else:
            nextStart = tableEnd
        longest = max(duration, round(nextStart*1e-6 - elapsed, 9))
        required = []  # (event index, end of event, time needed after it)
        for eventIndex in blockList:
            event = eventList[eventIndex]
            if event.type == "rf":
                before = ("rf_dead", limits.rf_dead_time_us)
                after = ("rf_ringdown", limits.rf_ringdown_time_us)
                end = event.delay + event.shape_dur
            elif event.type == "adc":
                before = ("adc_dead_before", limits.adc_dead_time_us)
                after = ("adc_dead_after", limits.adc_dead_time_us)
                end = event.delay + event.num_samples*event.dwell
            else:
                continue
            if event.delay*1e6 < before[1] - 1e-3:
                deadTimes.append((before[0], offsetSteps[eventIndex].object,
                                  event.delay*1e6))
            required.append((eventIndex, end, after))
        padded = max([duration] + [end + after[1]*1e-6
                                   for _, end, after in required])
        padded = round(min(padded, longest), 9)
        for eventIndex, end, after in required:
            if (padded - end)*1e6 < after[1] - 1e-3:
                deadTimes.append((after[0], offsetSteps[eventIndex].object,
                                  (padded - end)*1e6))
        if padded > duration:
            eventList.append(pypulseq.make_delay(padded))
            blockList.append(len(eventList) - 1)
        elapsed += max(duration, padded)

    ## Waiting until the end of the table
    remaining = round(tableEnd*1e-6 - elapsed, 9)
    if remaining > 0:
        eventList.append(pypulseq.make_delay(remaining))
        eventIndexBlockList.append([len(eventList) - 1])

    stepInfoList =  [eventList, rfSpoilingList, 
                     allEquationsList, variableEventsList, 
                     rfSpoilingInc, eventIndexBlockList, deadTimes,
                     offsetSteps]
    return stepInfoList

########################################
## Converting the file from mtrk to Pulseq format using command line for input
################################################################################
#print("Converting mtrk to Pulseq format")
#print("mtrk file to convert: ")
#fileToConvert = input()
#print("Pulseq file to create: ")
#outputFile = input()

#fileToConvert = "mprage.mtrk"
#outputFile = "mprage.seq"
#fileToConvert = "se3d.mtrk"
#outputFile = "se3d.seq"

#mtrkToPulseqConverter(fileToConvert, outputFile)
