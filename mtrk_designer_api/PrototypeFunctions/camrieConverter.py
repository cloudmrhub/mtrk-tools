################################################################################
### mtrk project - Conversion tool for PSUdoMRI format in Camrie.            ###
### Version 0.1.1                                                            ###
### Anais Artiges and the mtrk project team at NYU - 04/29/2024              ###
################################################################################  

from SDL_read_write.pydanticSDLHandler import *
from mtrkToPulseqConverter import SequenceWalker
import numpy as np
import matplotlib.pyplot as plt
import struct
from struct import pack

RF_MAX_AMPLITUDE = 10.996  # In Volts, extracted from IDEA
AXES = ("rfMagn", "rfPhase", "x", "y", "z", "adc")
GRADIENT_AXES = {"read": "x", "phase": "y", "slice": "z"}


class CamrieWalker(SequenceWalker):
    """
    Plays the instructions as the Pulseq converter does (loops to any depth,
    counters, equations), and samples the events of each table on the gradient
    raster.
    """

    def __init__(self, sequence_data):
        super().__init__(sequence_data, seq=None, event_opts=None)
        self.grt_us = sequence_data.system.grt_us
        self.pieces = {axis: [] for axis in AXES}
        self.first_table = None  # samples of the first table with events

    def submit(self):
        """
        Appends the events of the current table to the timeline. The table ends
        with its last event or with its mark, whichever is later.
        """
        if not self.table:
            return
        grt = self.grt_us
        events = []  # (step, object, start [us])
        end = 0
        for step in self.table:
            start = self.value(step.time)
            if step.action in ("rf", "grad", "adc"):
                obj = self.sequence_data.objects[step.object]
                duration = obj.duration
                if step.action == "grad":
                    # the array can be one sample longer than the duration
                    duration = len(self.sequence_data.arrays[obj.array].data) * grt
                events.append((step, obj, start))
                end = max(end, start + duration)
            elif step.action == "mark":
                end = max(end, start)
        self.table = []

        size = int(np.ceil(end / grt - 1e-6))
        samples = {axis: np.zeros(size, dtype=np.float32) for axis in AXES}
        used = {axis: np.zeros(size, dtype=bool) for axis in "xyz"}
        time = np.arange(size) * grt
        for step, obj, start in events:
            first = int(start / grt + 1e-6)
            if step.action == "adc":
                samples["adc"][first:first + int(obj.duration / grt)] = 1
                continue
            data = np.array(self.sequence_data.arrays[obj.array].data, dtype=float)
            if step.action == "rf":
                # TO DO modulate rf pulse amplitude according to flip angle
                # the array holds (magnitude, phase) pairs
                magnitude, phase = data[0::2] * RF_MAX_AMPLITUDE, data[1::2]
                dwell = obj.duration / len(magnitude)
                rfTime = start + np.arange(-1, len(magnitude) + 1) * dwell
                inside = (time > rfTime[0]) & (time < rfTime[-1])
                for axis, values in (("rfMagn", magnitude), ("rfPhase", phase)):
                    samples[axis][inside] = np.interp(
                            time[inside], rfTime, np.concatenate(([0], values, [0])))
                # initial phase and frequency offset of the pulse; the phase of
                # the offset is zero at the center, as in the Pulseq converter
                frequency = self.value(getattr(obj, "freq_offset", 0))
                from_center = (time[inside] - start - obj.duration / 2) * 1e-6
                samples["rfPhase"][inside] += (np.deg2rad(obj.initial_phase)
                                        + 2 * np.pi * frequency * from_center)
                continue
            amplitude = obj.amplitude
            modifier = getattr(step, "amplitude", None)
            if modifier == "flip":
                amplitude = -amplitude
            elif modifier is not None:
                amplitude = self.value(modifier)  # an equation, in mT/m
            axis = GRADIENT_AXES[step.axis]
            span = slice(first, first + len(data))
            if used[axis][span].any():
                raise ValueError(f"gradients overlap on the {step.axis} axis")
            used[axis][span] = True
            samples[axis][span] = amplitude * data

        for axis in AXES:
            self.pieces[axis].append(samples[axis])
        if self.first_table is None and events:
            self.first_table = samples

    def timing(self):
        """
        The whole sequence: [rfMagn, rfPhase, x, y, z, adc, time].
        """
        axes = [np.concatenate(self.pieces[axis]) for axis in AXES]
        return axes + [np.arange(len(axes[0])) * self.grt_us]


def camrieConverter(sequence_data, plot=True):
    """
    Converts sequence data to the desired format using the CAMRIE conversion process.

    Args:
        sequence_data (PulseSequence): The input sequence data in SDL format.
        plot (bool): Whether to show the first TR and the whole chronogram.

    Returns:
        None
    """
    walker = CamrieWalker(sequence_data)
    walker.run()
    sequenceTiming = walker.timing()

    if plot:
        ### Plotting first sequence TR
        plotTR(walker.first_table, walker.grt_us)

        ### Plotting whole sequence chronogram
        plotChronogram(sequenceTiming)

    ### Converting to PSUdoMRI format
    convertToPsudomri(sequenceTiming, walker.grt_us)


def plotAxes(time, rfMagn, rfPhase, x, y, z, adc):
    fig, axis = plt.subplots(6, 1)
    for ax, data, label in zip(axis, (rfMagn, rfPhase, z, y, x, adc),
            ('RF Magnitude', 'RF Phase', 'Slice Selection (z)',
             'Phase Encoding (y)', 'Readout (x)', 'ADC')):
        ax.plot(time, data)
        ax.set_xlabel(label)
    plt.show()


def plotTR(samples, grt_us):
    """
    Plots the samples of one TR, as a dictionary with one array per axis.
    """
    plotAxes(np.arange(len(samples["adc"])) * grt_us,
             *(samples[axis] for axis in AXES))


def plotChronogram(sequenceTiming):
    """
    Plots the chronogram for the given sequence timing.

    Parameters:
    sequenceTiming (list): [rfMagn, rfPhase, x, y, z, adc, time].
    """
    plotAxes(sequenceTiming[-1], *sequenceTiming[:-1])


def convertToPsudomri(sequenceTiming, grt_us):
    """
    Converts sequence timing data to Psudomri format.

    Args:
        sequenceTiming (list): [rfMagn, rfPhase, x, y, z, adc, time].
        grt_us (int): Gradient raster time [us].

    Returns:
        None
    """
    rfMagnAxis, rfPhaseAxis, xAxis, yAxis, zAxis, adcAxis, timeAxis = sequenceTiming

    ### Header data
    totalNumberOfData = len(timeAxis) # TO DO: Is it exact?
    nbOfTransmitCoils = 1 # TO DO: Extract info from SDL?
    numberOfReceiveCoils = 1 # TO DO: Extract info from SDL?

    ### Sequence data
    receiverEvents = generateAxisHeader(adcAxis) # For now, we do not flag end of TR and crushing
    # For each time step, RF should provide real, imaginary, and offset parts
    combinedRf = np.zeros((len(rfMagnAxis), 3), dtype=np.float32)
    combinedRf[:, 0] = rfMagnAxis * np.cos(rfPhaseAxis)
    combinedRf[:, 1] = rfMagnAxis * np.sin(rfPhaseAxis)
    # TO DO: the offset (third column) stays zero

    dataToDump = [totalNumberOfData, nbOfTransmitCoils, numberOfReceiveCoils, 
                  len(timeAxis), 1, 
                  np.full(len(timeAxis), grt_us / 1000, dtype=np.float32), 
                  receiverEvents, 
                  len(combinedRf), 1, combinedRf.ravel(), 
                  generateAxisHeader(xAxis), generateAxisHeader(yAxis), 
                  generateAxisHeader(zAxis)]
    dumpToTextFile(dataToDump)
    dumpToBinaryFile(dataToDump)

def dumpToTextFile(dataToDump):
    """
    Dump the given data to a text file.

    Args:
        dataToDump (list): The data to be dumped.

    Returns:
        None
    """
    ### Dumping in text file
    with open('Sequence.txt', 'w') as textSequenceFile:
        for data in dataToDump:
            values = np.atleast_1d(data)
            for first in range(0, len(values), 100000):
                # str of the numpy values keeps float32 numbers short
                chunk = values[first:first + 100000]
                textSequenceFile.write('\n'.join(map(str, chunk)) + '\n')

def dumpToBinaryFile(dataToDump):
    """
    Dump the given data to a binary PSudoMRI file.

    Args:
        dataToDump (list): The data to be dumped.

    Returns:
        None
    """
    with open('Sequence.seqn', 'wb') as binarySequenceFile:
        for data in dataToDump:
            np.asarray(data, dtype=np.float32).tofile(binarySequenceFile)


def generateAxisHeader(axisData):
    """
    Generate the axis header data.

    Args:
        axisData (array): The axis data.

    Returns:
        array: number of elements per loop, number of loops and the data.
    """
    header = np.array([len(axisData), 1], dtype=np.float32)
    return np.concatenate((header, axisData)).astype(np.float32)

def listToBinary(data, fileName):
    """
    Converts a list of data to binary format and saves it to a file.

    Args:
        data (list): The list of data to be converted.
        fileName (str): The name of the file to save the binary data to.

    Returns:
        None
    """
    listToDump = np.array(data).astype('float32')
    listToDump.tofile(fileName)

import struct

def binary(num):
    """
    Source: https://stackoverflow.com/questions/16444726/binary-representation-of-float-in-python-bits-not-hex
    Converts a floating-point number to its binary representation.

    Args:
        num (float): The floating-point number to convert.

    Returns:
        str: The binary representation of the input number.
    """
    return ''.join('{:0>8b}'.format(c) for c in struct.pack('!f', num))
