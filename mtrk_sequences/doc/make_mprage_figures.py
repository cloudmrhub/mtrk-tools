"""
Figures of mprage_generator.md, made from mprage.mtrk and the simulated image.

    python mprage_generator.py     (in mtrk_sequences, writes mprage.mtrk)
    julia sim_brain_mprage.jl      (in mtrk_sequences, writes mprage.nii.gz)
    python doc/make_mprage_figures.py [path/to/mprage.nii.gz]

Needs numpy and matplotlib.
"""
import json
import sys

import matplotlib.pyplot as plt

import make_flair_figures as figures   # the plotting of the FLAIR figures

DOC = figures.DOC
NIFTI = DOC.parent / "mprage.nii.gz"
figures.mtrk = mtrk = json.loads((DOC.parent / "mprage.mtrk").read_text())


def label(ax, time, text, ha="left"):
    """Text at the top of an axis, at this time."""
    ax.annotate(text, (time, 1), xycoords=("data", "axes fraction"),
                xytext=(3 if ha == "left" else -3, -3),
                textcoords="offset points", va="top", ha=ha, fontsize=9)


def headroom(ax):
    low, high = ax.get_ylim()
    ax.set_ylim(low, high * 1.3)


def overview():
    """The loops of "main" one after the other: one row each for RF and ADC."""
    events, parts, time = [], [], 0
    for loop in mtrk["instructions"]["main"]["steps"]:
        start, block = time, loop["steps"][0]["block"]
        for i in range(loop["range"]):
            time = figures.run(block, time, events, {loop["counter"]: i})
        parts.append((block, loop["range"], start / 1e6, time / 1e6))
    names = {"block_TR_dummy": ("{} dummy TRs (no ADC)", "#898781"),
             "block_TR": ("{} TRs, one partition each", "#2a78d6")}

    fig, axes = plt.subplots(3, 1, figsize=(14, 4.5), sharex=True,
                             height_ratios=[.6, .6, .4])
    rows = {"rf_inversion": (axes[0], "#4a3aa7", "inversion"),
            "rf_excitation": (axes[1], "#4a3aa7", "excitation"),
            "adc": (axes[2], "#52514e", "ADC")}
    for name, (ax, color, text) in rows.items():
        ax.broken_barh([(t / 1e6, mtrk["objects"][name]["duration"] / 1e6)
                        for t, step, _ in events if step["object"] == name],
                       (0, 1), color=color)
        ax.set_ylim(0, 1.6)
        ax.set_yticks([])
        ax.set_ylabel(text, rotation=0, ha="right", va="center")
    for block, count, start, end in parts:
        text, color = names[block]
        for ax in axes:
            ax.axvspan(start, end, color=color, alpha=.15, lw=0)
        label(axes[0], start, text.format(count))
    axes[2].set_xlim(0, time / 1e6)
    axes[2].set_xlabel("time [s]")
    fig.suptitle("Whole sequence")
    fig.tight_layout()
    fig.savefig(DOC / "mprage_overview.png", dpi=150)


def one_tr():
    fig, axes, events = figures.plot_block(
        "block_TR", "mprage_tr.png",
        "One TR: inversion, TI, train of 256 gradient echoes and recovery",
        unit=1e6, unit_name="s")
    exc = [t for t, step, _ in events if step["object"] == "rf_excitation"]
    headroom(axes[0])
    label(axes[0], 0, "inversion")
    label(axes[0], exc[0] / 1e6, "gradient echo train")
    center = exc[len(exc) // 2] / 1e6
    for ax in axes[:4]:
        ax.axvline(center, color="#52514e", lw=.8, ls="--")
    label(axes[0], center, "ky = 0, TI")
    fig.savefig(DOC / "mprage_tr.png", dpi=150)


def echoes(count=3):
    """A few gradient echoes at the center of the train of one partition."""
    events, time = [], 0
    n_y = mtrk["infos"]["pelines"]
    lines = range(n_y // 2 - 1, n_y // 2 - 1 + count)
    for line in lines:
        time = figures.run("block_GRE", time, events, {2: line, 3: 0})
    # plot_block takes a block: a temporary one with these echoes
    mtrk["instructions"]["figure_echoes"] = {"steps": [
        {**step, "time": int(t),
         **({"amplitude": figures.value(step["amplitude"], counters)}
            if "amplitude" in step else {})}
        for t, step, counters in events]
        + [{"action": "mark", "time": int(time)}]}
    fig, axes, events = figures.plot_block(
        "figure_echoes", "mprage_echoes.png",
        f"{count} gradient echoes around ky = 0 (first partition)")
    del mtrk["instructions"]["figure_echoes"]


if __name__ == "__main__":
    overview()
    one_tr()
    echoes()
    path = sys.argv[1] if len(sys.argv) > 1 else NIFTI
    figures.sim_result(path, "mprage_sim_result.png", "Simulated T1 MPRAGE")
