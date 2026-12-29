"""
Figures of se3d_generator.md, made from se3d.mtrk and the simulated images.

    python se3d_generator.py     (in mtrk_sequences, writes se3d.mtrk)
    julia sim_brain_se3d.jl      (in mtrk_sequences, writes se3d.nii.gz)
    python doc/make_se3d_figures.py [path/to/se3d.nii.gz]

Needs numpy and matplotlib.
"""
import json
import sys

import make_flair_figures as figures   # the plotting of the FLAIR figures

DOC = figures.DOC
NIFTI = DOC.parent / "se3d.nii.gz"
figures.mtrk = json.loads((DOC.parent / "se3d.mtrk").read_text())


def one_tr():
    """The first TR (lowest partition and line); the rest of the TR is empty."""
    fig, axes, _ = figures.plot_block(
        "block_TR", "se3d_tr.png",
        "Events of one TR (lowest partition and phase-encoding line)")
    axes[4].set_xlim(-0.5, 30)         # ms; then only the wait until TR
    fig.savefig(DOC / "se3d_tr.png", dpi=150)


if __name__ == "__main__":
    one_tr()
    figures.sim_result(sys.argv[1] if len(sys.argv) > 1 else NIFTI,
                       "se3d_sim_result.png", "Simulated 3D spin echo")
