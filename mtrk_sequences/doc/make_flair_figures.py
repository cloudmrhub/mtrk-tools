"""
Figures of flair_generator.md, made from flair.mtrk and the simulated image.

    python flair_generator.py      (in mtrk_sequences, writes flair.mtrk)
    julia sim_brain_flair.jl       (in mtrk_sequences, writes flair.nii.gz)
    python doc/make_flair_figures.py [path/to/flair.nii.gz]

Needs numpy and matplotlib.
"""
import gzip
import json
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

DOC = Path(__file__).resolve().parent
NIFTI = DOC.parent / "flair.nii.gz"
mtrk = json.loads((DOC.parent / "flair.mtrk").read_text())


def value(entry, counters):
    """A number of the file, which can be given by an equation."""
    if not isinstance(entry, dict):
        return entry
    text = mtrk["equations"][entry["equation"]]["equation"]
    text = re.sub(r"set\((\w+)\)", lambda m: str(mtrk["settings"][m[1]]), text)
    text = re.sub(r"ctr\((\d)\)", lambda m: str(counters.get(int(m[1]), 0)), text)
    return eval(text)


def run(block, start, events, counters={}):
    """Collects the events of a block from time start [us], returns its end."""
    time = start
    for step in mtrk["instructions"][block]["steps"]:
        action = step["action"]
        if action == "run_block":
            time = run(step["block"], time, events, counters)
        elif action == "loop":
            for i in range(step["range"]):
                for inner in step["steps"]:
                    time = run(inner["block"], time, events,
                               {**counters, step["counter"]: i})
        elif action in ("rf", "grad", "adc"):
            # event times can be given by an equation too
            events.append((time + int(value(step["time"], counters)), step,
                           counters))
        elif action == "mark":
            return time + value(step["time"], counters)
    return time


def plot_block(block, filename, title, zero=0, unit=1e3, unit_name="ms"):
    events = []
    end = run(block, 0, events)
    n = end // 10 + 1                              # gradient raster of 10 us
    grads = {axis: np.zeros(n) for axis in ("slice", "phase", "read")}

    fig, axes = plt.subplots(5, 1, figsize=(14, 8), sharex=True,
                             height_ratios=[1, 1, 1, 1, .3])
    for time, step, counters in events:
        obj = mtrk["objects"][step["object"]]
        if step["action"] == "grad":
            amplitude = value(step.get("amplitude", obj["amplitude"]), counters)
            wave = np.array(mtrk["arrays"][obj["array"]]["data"]) * amplitude
            grads[step["axis"]][time // 10:time // 10 + len(wave)] += wave
        elif step["action"] == "rf":
            data = np.array(mtrk["arrays"][obj["array"]]["data"])
            magnitude, phase = data[0::2], data[1::2]
            dt = obj["duration"] / len(magnitude)  # us
            # B1 in Hz, scaled to the flip angle as in the Pulseq conversion
            area = abs(np.sum(magnitude * np.exp(1j * phase))) * dt * 1e-6
            b1 = magnitude * obj["flipangle"] / 360 / area
            t = time + (np.arange(len(b1)) + .5) * dt
            axes[0].plot((t - zero) / unit, b1, color="#4a3aa7", lw=1)
        else:
            stop = time + obj["duration"]
            axes[4].axvspan((time - zero) / unit, (stop - zero) / unit,
                            color="#52514e", lw=0)

    t = (np.arange(n) * 10 - zero) / unit
    for ax, axis, color in zip(axes[1:4], grads, ("#2a78d6", "#008300", "#eb6834")):
        ax.plot(t, grads[axis], color=color, lw=1)
        ax.set_ylabel(f"G {axis}\n[mT/m]")
    axes[0].set_ylabel("RF |B1|\n[Hz]")
    axes[4].set_ylabel("ADC")
    axes[4].set_yticks([])
    axes[4].set_xlim(-zero / unit - .01 * end / unit, (end - zero) / unit * 1.01)
    axes[4].set_xlabel(f"time [{unit_name}]")
    fig.suptitle(title)
    fig.align_ylabels()
    fig.tight_layout()
    fig.savefig(DOC / filename, dpi=150)
    return fig, axes, events


def full_tr():
    fig, axes, events = plot_block(
        "block_TR", "flair_tr.png",
        "One TR of a concatenation: inversion, TI, readout and recovery",
        unit=1e6, unit_name="s")
    starts = {step["object"]: time / 1e6 for time, step, _ in events
              if step["action"] == "rf"}
    for name, label in (("rf_inversion", "inversion"),
                        ("rf_excitation", "excitation + echo train")):
        axes[0].annotate(label, (starts[name], 1), xytext=(4, -4),
                         xycoords=("data", "axes fraction"),
                         textcoords="offset points", va="top")
    fig.savefig(DOC / "flair_tr.png", dpi=150)


def readout_train():
    # times relative to the center of the excitation
    exc = next(s for s in mtrk["instructions"]["block_TSE"]["steps"]
               if s.get("object") == "rf_excitation")
    zero = exc["time"] + mtrk["objects"]["rf_excitation"]["duration"] // 2
    plot_block("block_TSE", "flair_readout_train.png",
               "Readout of one slice (first shot): fat saturation, excitation "
               f"and echo train, effective TE {mtrk['settings']['TE'] / 1000} ms",
               zero=zero)


def sim_result(path, filename="flair_sim_result.png",
               title="Simulated T2-FLAIR TSE"):
    raw = gzip.decompress(Path(path).read_bytes())  # NIfTI, 32 bit floats
    shape = np.frombuffer(raw, "<i2", 3, 42)        # phase, readout, slices
    offset = int(np.frombuffer(raw, "<f4", 1, 108)[0])
    image = np.frombuffer(raw, "<f4", shape.prod(), offset).reshape(shape, order="F")

    # a grid which is as square as possible, at least as wide as it is high
    ncols = int(np.ceil(np.sqrt(shape[2])))
    nrows = int(np.ceil(shape[2] / ncols))
    fig, axes = plt.subplots(nrows, ncols, facecolor="black", squeeze=False,
                             figsize=(4 * ncols, 4 * nrows + .5))
    # window for the brain: a bright skin clips
    vmax = 1.8 * np.median(image[image > .1 * np.percentile(image, 99)])
    for ax in axes.flat:
        ax.axis("off")
    for i, ax in zip(range(shape[2]), axes.flat):
        ax.imshow(image[:, :, i], cmap="gray", vmin=0, vmax=vmax)
        ax.set_title(f"slice {i + 1}", color="white")
    fig.suptitle(title, color="white")
    fig.tight_layout()
    fig.savefig(DOC / filename, dpi=150, facecolor="black")


if __name__ == "__main__":
    full_tr()
    readout_train()
    sim_result(sys.argv[1] if len(sys.argv) > 1 else NIFTI)
