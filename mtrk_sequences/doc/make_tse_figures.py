"""
Figures of tse_generator.md, made from tse.mtrk and the simulated image.

    python tse_generator.py        (in mtrk_sequences, writes tse.mtrk)
    julia sim_brain_tse.jl         (in mtrk_sequences, writes tse.nii.gz)
    python doc/make_tse_figures.py [path/to/tse.nii.gz]

Needs numpy and matplotlib.
"""
import json
import sys

import matplotlib.pyplot as plt
import numpy as np

import make_flair_figures as figures   # the plotting of the FLAIR figures

DOC = figures.DOC
NIFTI = DOC.parent / "tse.nii.gz"
figures.mtrk = mtrk = json.loads((DOC.parent / "tse.mtrk").read_text())


def label(ax, time, text, ha="left", line=0):
    """Text at the top of an axis, at this time; line 1 is below line 0."""
    ax.annotate(text, (time, 1), xycoords=("data", "axes fraction"),
                xytext=(3 if ha == "left" else -3, -3 - 13 * line),
                textcoords="offset points", va="top", ha=ha, fontsize=9)


def headroom(ax):
    """Room for the labels above the curve."""
    low, high = ax.get_ylim()
    ax.set_ylim(low, high * 1.3)


def rf_times(events, name):
    return [time for time, step, _ in events if step["object"] == name]


def overview():
    # the loops of "main" one after the other, with their start and end
    events, parts, time = [], [], 0
    for loop in mtrk["instructions"]["main"]["steps"]:
        start, block = time, loop["steps"][0]["block"]
        for i in range(loop["range"]):
            time = figures.run(block, time, events, {loop["counter"]: i})
        parts.append((block, loop["range"], start / 1e6, time / 1e6))
    names = {"block_ref_slice": ("reference scan", "#eda100"),
             "block_TR_dummy": ("dummy TR", "#898781"),
             "block_TR": ("TSE: {} TRs", "#2a78d6")}

    # RF magnitude and ADC windows of the whole sequence
    rf, adc = [], []
    for start, step, _ in events:
        obj = mtrk["objects"][step["object"]]
        if step["action"] == "rf":
            data = np.array(mtrk["arrays"][obj["array"]]["data"])
            magnitude, phase = data[0::2], data[1::2]
            dt = obj["duration"] / len(magnitude)
            area = abs(np.sum(magnitude * np.exp(1j * phase))) * dt * 1e-6
            peak = magnitude.max() * obj["flipangle"] / 360 / area
            rf.append(((start + obj["duration"] / 2) / 1e6, peak))
        elif step["action"] == "adc":
            adc.append((start / 1e6, obj["duration"] / 1e6))
    rf_t, rf_peak = np.array(rf).T

    zoom = parts[0][3] + .6                    # reference scan and a bit more
    fig = plt.figure(figsize=(14, 7), layout="constrained")
    titles = ("Whole sequence",
              f"The first {zoom:.1f} s: reference scan of all slices, "
              "then the first dummy TR (no ADC)")
    for panel, title, right in zip(fig.subfigures(2, 1), titles,
                                   (time / 1e6, zoom)):
        panel.suptitle(title, fontsize=10)
        top, bottom = panel.subplots(2, 1, sharex=True, height_ratios=[1, .3])
        top.vlines(rf_t, 0, rf_peak, color="#4a3aa7", lw=.6)
        top.set_ylim(0, rf_peak.max() * 1.3)
        bottom.broken_barh(adc, (0, 1), color="#52514e")
        bottom.set_yticks([])
        top.set_ylabel("RF peak [Hz]")
        bottom.set_ylabel("ADC")
        for block, count, start, end in parts:
            text, color = names[block]
            for ax in (top, bottom):
                ax.axvspan(start, end, color=color, alpha=.15, lw=0)
            if start < right:
                # the reference scan is short: its label gets a line of its own
                label(top, start, text.format(count),
                      line=int(block == "block_ref_slice" and right > zoom))
        top.set_xlim(0, right)
        bottom.set_xlabel("time [s]")
    fig.savefig(DOC / "tse_overview.png", dpi=150)


def reference_scan():
    fig, axes, events = figures.plot_block(
        "block_ref_slice", "tse_reference.png",
        "Reference scan of one slice: excitation, a first echo without ADC and "
        "64 lines, one echo each")
    headroom(axes[0])
    label(axes[0], 12, "90° excitation, 100° first refocusing (the two tall "
                       "pulses), then 20° refocusing pulses")
    fig.savefig(DOC / "tse_reference.png", dpi=150)


def one_tr():
    fig, axes, events = figures.plot_block(
        "block_TR", "tse_tr.png",
        "One TR of the TSE part: the echo trains of all slices and recovery",
        unit=1e6, unit_name="s")
    headroom(axes[0])
    # the even-numbered slices first; the labels alternate between two lines
    n = mtrk["infos"]["slices"]
    order = [*range(2, n + 1, 2), *range(1, n + 1, 2)]
    for i, (time, number) in enumerate(zip(rf_times(events, "rf_fatsat"), order)):
        label(axes[0], time / 1e6, f"slice {number}", line=i % 2)
    label(axes[0], 2, "recovery until TR = 6.55 s")
    fig.savefig(DOC / "tse_tr.png", dpi=150)


def echo_train():
    # times relative to the center of the excitation
    events = []
    figures.run("block_slice", 0, events)
    zero = (rf_times(events, "rf_excitation")[0]
            + mtrk["objects"]["rf_excitation"]["duration"] // 2)
    fig, axes, events = figures.plot_block(
        "block_slice", "tse_readout_train.png",
        "One slice (first shot): fat suppression, saturation band, "
        f"{mtrk['settings']['etl']} echoes and flip-back, effective TE "
        f"{mtrk['settings']['TE'] / 1000} ms", zero=zero)
    headroom(axes[0])
    for name, text, ha in (("rf_fatsat", "SPAIR", "left"),
                           ("rf_satband", "sat. band", "right"),
                           ("rf_excitation", "90°", "right"),
                           ("rf_refocusing", "refocusing", "left"),
                           ("rf_flip_back", "flip-back", "right")):
        time = (rf_times(events, name)[0] - zero) / 1e3
        if name == "rf_flip_back":
            time += 2
        label(axes[0], time, text, ha=ha, line=int(name == "rf_satband"))
    fig.savefig(DOC / "tse_readout_train.png", dpi=150)


if __name__ == "__main__":
    overview()
    reference_scan()
    one_tr()
    echo_train()
    figures.sim_result(sys.argv[1] if len(sys.argv) > 1 else NIFTI,
                       "tse_sim_result.png", "Simulated T2 TSE (GRAPPA, factor 2)")
