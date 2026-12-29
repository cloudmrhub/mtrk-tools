################################################################################
### mtrk project - SDL file generator designing a spin echo 2D sequence          ###
### Version 0.2.0                                                            ###
### Anais Artiges and the mtrk project team at NYU                           ###
################################################################################
"""
2D single-slice Cartesian spin echo: one phase-encoding line per TR.
"""

from spin_echo import spin_echo, write, System, PulseSequence


def se2d_generator(
    n_x: int = 128,
    n_y: int = 128,
    fov_mm: float = 260,
    slice_thickness_mm: float = 5,
    te_us: int = 20000,
    tr_us: int = 5000000,
    flip_exc_deg: int = 90,
    flip_ref_deg: int = 180,
    bandwidth_per_pixel: float = 781.25,
    rf_duration_us: int = 2560,
    rf_tbw: float = 4,
    crusher_cycles: float = 5,
    readout_os: int = 2,
    system: System | None = None,
) -> PulseSequence:
    """
    Generates the 2D spin echo sequence.

    rf_tbw is the time-bandwidth product of the sinc pulse, which sets the
    selection gradient; it does not change the pulse. crusher_cycles is the
    dephasing in cycles across a slice of each crusher and of the spoiler.

    Returns:
        PulseSequence: The created sequence data object.
    """
    return spin_echo(
        n_x, n_y, fov_mm, slice_thickness_mm, te_us, tr_us, flip_exc_deg,
        flip_ref_deg, bandwidth_per_pixel, rf_duration_us, rf_tbw,
        crusher_cycles, readout_os, system)


# writes se2d.mtrk and se2d.seq next to this script
if __name__ == "__main__":
    write(se2d_generator(), __file__, "se2d")
