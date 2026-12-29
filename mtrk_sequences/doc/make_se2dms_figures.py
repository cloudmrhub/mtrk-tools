"""
Figures of se2dms_generator.md, made from se2dms.mtrk and the simulated images.

    python se2dms_generator.py     (in mtrk_sequences, writes se2dms.mtrk)
    julia sim_brain_se2dms.jl      (in mtrk_sequences, writes se2dms.nii.gz)
    python doc/make_se2dms_figures.py [path/to/se2dms.nii.gz]

Needs numpy and matplotlib.
"""
import json
import sys

import make_flair_figures as figures   # the plotting of the FLAIR figures

DOC = figures.DOC
NIFTI = DOC.parent / "se2dms.nii.gz"
figures.mtrk = json.loads((DOC.parent / "se2dms.mtrk").read_text())


def one_tr():
    """The first TR (lowest slice and line); the rest of the TR is empty."""
    fig, axes, _ = figures.plot_block(
        "block_TR", "se2dms_tr.png",
        "Events of one TR (lowest slice and phase-encoding line)")
    axes[4].set_xlim(-0.5, 30)         # ms; then only the wait until TR
    fig.savefig(DOC / "se2dms_tr.png", dpi=150)


if __name__ == "__main__":
    one_tr()
    figures.sim_result(sys.argv[1] if len(sys.argv) > 1 else NIFTI,
                       "se2dms_sim_result.png", "Simulated 2D multislice spin echo")
