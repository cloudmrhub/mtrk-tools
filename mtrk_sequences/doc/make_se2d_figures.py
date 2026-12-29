"""
Figures of se2d_generator.md, made from se2d.mtrk and the simulated image.

    python se2d_generator.py       (in mtrk_sequences, writes se2d.mtrk)
    julia sim_brain_se2d.jl        (in mtrk_sequences, writes se2d.nii.gz)
    python doc/make_se2d_figures.py [path/to/se2d.nii.gz]

Needs numpy and matplotlib.
"""
import json
import sys

import make_flair_figures as figures   # the plotting of the FLAIR figures

DOC = figures.DOC
NIFTI = DOC.parent / "se2d.nii.gz"
figures.mtrk = json.loads((DOC.parent / "se2d.mtrk").read_text())


def one_tr():
    """The events of the line at k = 0; the rest of the TR is empty."""
    n_y = figures.mtrk["infos"]["pelines"]
    fig, axes, _ = figures.plot_block(
        "block_TR", "se2d_tr.png",
        "Events of one TR (highest phase-encoding line)")
    axes[4].set_xlim(-0.5, 30)         # ms; then only the wait until TR
    fig.savefig(DOC / "se2d_tr.png", dpi=150)


if __name__ == "__main__":
    one_tr()
    figures.sim_result(sys.argv[1] if len(sys.argv) > 1 else NIFTI,
                       "se2d_sim_result.png", "Simulated 2D spin echo")
