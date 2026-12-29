"""
Figures of gre2d_generator.md, made from gre2d.mtrk and the simulated images.

    python gre2d_generator.py     (in mtrk_sequences, writes gre2d.mtrk)
    julia sim_brain_gre2d.jl      (in mtrk_sequences, writes gre2d.nii.gz)
    julia sim_brain_gre2d_forced_spoil.jl   (writes gre2d_forced_spoil.nii.gz)
    python doc/make_gre2d_figures.py [path/to/gre2d.nii.gz]

Needs numpy and matplotlib.
"""
import gzip
import json
import sys

import make_flair_figures as figures   # the plotting of the FLAIR figures
import matplotlib.pyplot as plt
import numpy as np

DOC = figures.DOC
NIFTI = DOC.parent / "gre2d.nii.gz"
NIFTI_FORCED = DOC.parent / "gre2d_forced_spoil.nii.gz"
figures.mtrk = json.loads((DOC.parent / "gre2d.mtrk").read_text())


def load_slice(path):
    """The image of a single-slice NIfTI file of 32 bit floats."""
    raw = gzip.decompress(path.read_bytes())
    shape = np.frombuffer(raw, "<i2", 3, 42)
    offset = int(np.frombuffer(raw, "<f4", 1, 108)[0])
    image = np.frombuffer(raw, "<f4", shape.prod(), offset)
    return image.reshape(shape, order="F")[:, :, 0]


def forced_spoil_result():
    """The images without and with forced spoiling, on one gray scale."""
    images = [load_slice(path) for path in (NIFTI, NIFTI_FORCED)]
    vmax = np.percentile(images[1], 99.5)
    fig, axes = plt.subplots(1, 2, figsize=(8, 4.5), facecolor="black")
    titles = ("sim_brain_gre2d.jl", "sim_brain_gre2d_forced_spoil.jl")
    for ax, image, title in zip(axes, images, titles):
        ax.imshow(image, cmap="gray", vmin=0, vmax=vmax)
        ax.set_title(title, color="white", fontsize=10)
        ax.axis("off")
    fig.suptitle("Forced spoiling, same phantom", color="white")
    fig.tight_layout()
    fig.savefig(DOC / "gre2d_forced_spoil_sim_result.png", dpi=150,
                facecolor="black")


if __name__ == "__main__":
    fig, axes, _ = figures.plot_block(
        "block_TR", "gre2d_tr.png",
        "Events of one TR" + (" (lowest line)"))
    axes[4].set_xlim(-0.3, 12)         # ms; then only the wait until TR
    fig.savefig(DOC / "gre2d_tr.png", dpi=150)
    figures.sim_result(sys.argv[1] if len(sys.argv) > 1 else NIFTI,
                       "gre2d_sim_result.png", "Simulated 2D gradient echo")
    forced_spoil_result()
