"""
Figures of gre3d_generator.md, made from gre3d.mtrk and the simulated images.

    python gre3d_generator.py     (in mtrk_sequences, writes gre3d.mtrk)
    julia sim_brain_gre3d.jl      (in mtrk_sequences, writes gre3d.nii.gz)
    julia sim_brain_gre3d_forced_spoil.jl   (writes gre3d_forced_spoil.nii.gz)
    python doc/make_gre3d_figures.py [path/to/gre3d.nii.gz]

Needs numpy and matplotlib.
"""
import gzip
import json
import sys

import make_flair_figures as figures   # the plotting of the FLAIR figures
import matplotlib.pyplot as plt
import numpy as np

DOC = figures.DOC
NIFTI = DOC.parent / "gre3d.nii.gz"
NIFTI_FORCED = DOC.parent / "gre3d_forced_spoil.nii.gz"
figures.mtrk = json.loads((DOC.parent / "gre3d.mtrk").read_text())


def load_volume(path):
    """The images of a NIfTI file of 32 bit floats."""
    raw = gzip.decompress(path.read_bytes())
    shape = np.frombuffer(raw, "<i2", 3, 42)
    offset = int(np.frombuffer(raw, "<f4", 1, 108)[0])
    image = np.frombuffer(raw, "<f4", shape.prod(), offset)
    return image.reshape(shape, order="F")


def forced_spoil_result():
    """Three partitions without and with forced spoiling, on one gray scale."""
    volumes = [load_volume(path) for path in (NIFTI, NIFTI_FORCED)]
    n_z = volumes[1].shape[2]
    partitions = (n_z // 4, n_z // 2, 3 * n_z // 4)
    vmax = np.percentile(volumes[1], 99.5)
    fig, axes = plt.subplots(2, 3, figsize=(12, 9), facecolor="black")
    names = ("sim_brain_gre3d.jl", "sim_brain_gre3d_forced_spoil.jl")
    for row, volume, name in zip(axes, volumes, names):
        for ax, z in zip(row, partitions):
            ax.imshow(volume[:, :, z], cmap="gray", vmin=0, vmax=vmax)
            ax.set_title(f"{name}, slice {z + 1}", color="white", fontsize=9)
            ax.axis("off")
    fig.suptitle("Forced spoiling, same phantom", color="white")
    fig.tight_layout()
    fig.savefig(DOC / "gre3d_forced_spoil_sim_result.png", dpi=150,
                facecolor="black")


if __name__ == "__main__":
    fig, axes, _ = figures.plot_block(
        "block_TR", "gre3d_tr.png",
        "Events of one TR" + (" (lowest partition and line)"))
    axes[4].set_xlim(-0.3, 12)         # ms; then only the wait until TR
    fig.savefig(DOC / "gre3d_tr.png", dpi=150)
    figures.sim_result(sys.argv[1] if len(sys.argv) > 1 else NIFTI,
                       "gre3d_sim_result.png", "Simulated 3D gradient echo")
    if NIFTI_FORCED.exists():
        forced_spoil_result()
