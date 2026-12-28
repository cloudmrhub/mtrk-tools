"""
Helper functions shared by the sequence generators (flair_generator.py and
tse_generator.py here, mprage_generator.py in mtrk_designer_api).

Importing this module makes the tools of mtrk_designer_api importable.
"""
import math
import sys
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parents[1] / "mtrk_designer_api"))

import numpy as np

from SDL_read_write.pydanticSDLHandler import *
from External import adiabatic
from simpleWaveformGenerator import pulse_designer

GAMMA = 42.577e6  # Hz/T


# =============================================================================
# Gradient waveforms
# =============================================================================
def to_grid(time_us, grt_us):
    """time_us rounded up to the gradient raster."""
    return int(np.ceil(time_us / grt_us - 1e-6)) * grt_us


def trapezoid(area, system):
    """
    Shortest trapezoid with exactly this area [mT/m*us] within the limits.

    Returns:
        normalized waveform and amplitude [mT/m].
    """
    grt_us = system.grt_us
    slew = system.slew_mTm_ms * 1e-3  # mT/m/us
    ramp_max = int(np.ceil(system.gmax_mTm / slew / grt_us))
    # triangle (flat top of two points at most), else full ramps and a flat top
    for ramp in range(1, ramp_max + 1):
        amp = abs(area) / ((ramp + 1) * grt_us)
        if amp <= min(system.gmax_mTm, slew * ramp * grt_us):
            flat = 0
            break
    else:
        ramp = ramp_max
        flat = max(0, int(np.ceil(abs(area) / (system.gmax_mTm * grt_us) - (ramp + 1))))
        amp = abs(area) / ((ramp + 1 + flat) * grt_us)
    waveform = np.concatenate((np.linspace(0, 1, ramp + 1), np.ones(flat),
                               np.linspace(1, 0, ramp + 1)))
    return waveform, float(np.sign(area) * amp)


def lobe(ramp_up_us, duration_us, ramp_down_us, system):
    """
    Normalized trapezoid shape: duration_us includes
    the ramp up but not the ramp down. Its area is the amplitude times
    (duration_us - ramp_up_us / 2 + ramp_down_us / 2).
    """
    up, down = ramp_up_us // system.grt_us, ramp_down_us // system.grt_us
    flat = duration_us // system.grt_us - up - 1
    return np.concatenate((np.linspace(0, 1, up + 1), np.ones(flat),
                           np.linspace(1, 0, down + 1)))


def symmetric_gradient(amp, center_us, margin_us, system):
    """
    Trapezoid of amplitude amp [mT/m] with a flat top of at least center_us,
    extended on both sides so that margin_us pass between the start of the
    gradient and the event on the flat top. The waveform is symmetric and has an
    even number of points, so its center lies on the gradient raster.

    Returns:
        normalized waveform and start of the flat part for the event [us].
    """
    if amp > system.gmax_mTm:
        raise ValueError(f"a gradient of {amp:.1f} mT/m is needed, "
                         f"more than {system.gmax_mTm}")
    grt_us = system.grt_us
    ramp = max(1, int(np.ceil(amp / system.slew_mTm_ms * 1e3 / grt_us)))
    lead = max(0, int(np.ceil(margin_us / grt_us)) - (ramp + 1))
    flat = int(np.ceil(center_us / grt_us - 1e-6))
    flat += flat % 2
    waveform = np.concatenate((np.linspace(0, 1, ramp + 1),
                               np.ones(lead + flat + lead),
                               np.linspace(1, 0, ramp + 1)))
    return waveform, (ramp + 1 + lead) * grt_us


# =============================================================================
# RF pulse shapes
# =============================================================================
def rf_samples(duration_us, rf_dt_us):
    """
    Number of RF samples and their spacing [us]: at most rf_dt_us, and finer for
    short pulses to have 100 samples.
    """
    dt = math.gcd(int(duration_us), int(rf_dt_us))
    while duration_us / dt < 100 and dt % 2 == 0:
        dt //= 2
    return int(duration_us) // dt, dt


def slr_pulse(tbw, duration_us, pulse_type, rf_dt_us):
    """Magnitude and phase of an SLR pulse."""
    samples, _ = rf_samples(duration_us, rf_dt_us)
    return pulse_designer("slr", [tbw, samples, 0.01, 0.01, pulse_type, "ls"])


def gaussian_pulse(duration_us, sigma_us, rf_dt_us):
    """Magnitude and phase of a Gaussian pulse."""
    samples, dt = rf_samples(duration_us, rf_dt_us)
    t = (np.arange(samples) - (samples - 1) / 2) * dt
    return np.exp(-0.5 * (t / sigma_us) ** 2), np.zeros(samples)


def hypsec_pulse(duration_us, beta, mu, b1_hz, rf_dt_us):
    """
    Hyperbolic secant inversion: magnitude, phase and the "flip angle" [deg]. The
    converters scale a pulse so that its complex sum gives this angle, so it is
    chosen to result in the peak B1 b1_hz; it is not the rotation of the
    magnetization of this adiabatic pulse.
    """
    samples, dt = rf_samples(duration_us, rf_dt_us)
    magnitude, frequency = adiabatic.hypsec(samples, beta, -mu,
                                            duration_us * 1e-6)
    phase = np.cumsum(frequency) * dt * 1e-6
    area = abs(np.sum(magnitude * np.exp(1j * phase))) * dt * 1e-6
    return magnitude, phase, 360 * b1_hz * area


# =============================================================================
# Entries of the sequence file
# =============================================================================
def add_array(sequence_data, name, data, kind="float"):
    size = len(data) // 2 if kind == "complex_float" else len(data)
    sequence_data.arrays[name] = GradientTemplate(
        encoding="text", type=kind, size=size, data=list(data))


def add_rf(sequence_data, name, magnitude, phase, duration_us, flip, purpose,
           thickness, freq_offset=None, phase_deg=0):
    """RF object and its waveform; initial_phase stays 0."""
    phase = phase + np.deg2rad(phase_deg)  # part of the waveform
    add_array(sequence_data, name,
              np.column_stack((magnitude, phase)).ravel(), "complex_float")
    offset = {} if freq_offset is None else {"freq_offset": freq_offset}
    sequence_data.objects[name] = RfExcitation(
        array=name, duration=duration_us, initial_phase=0,
        thickness=thickness, flipangle=int(round(flip)), purpose=purpose,
        **offset)


def add_equation(sequence_data, name, text):
    """Adds an equation and returns the reference to it."""
    sequence_data.equations[name] = Equation(equation=text)
    return EquationRef(type="equation", equation=name)


# =============================================================================
# Instruction steps
# =============================================================================
def rf_step(name, time):
    return Rf(object=name, time=int(time),
              added_phase=AddedPhase(type="float", float=0))


def loop(counter, count, name):
    """Loop which runs the block name."""
    return Loop(counter=counter, range=count, steps=[RunBlock(block=name)])
