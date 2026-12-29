"""
2D spoiled Cartesian gradient echo (FLASH), T1-weighted at 3 T: one slice, one
phase-encoding line per TR.
"""

from gradient_echo import gradient_echo, System, PulseSequence
from spin_echo import write


def gre2d_generator(
    n_x: int = 128,
    n_y: int = 128,
    fov_mm: float = 260,
    slice_thickness_mm: float = 5,
    te_us: int = 3800,
    tr_us: int = 9800,
    flip_deg: float = 70,
    bandwidth_per_pixel: float = 311,
    rf_duration_us: int = 2560,
    rf_tbw: float = 4,
    read_spoil_cycles: float = 1,
    slice_spoil_cycles: float = 2,
    phase_spoil_cycles: float = 0,
    rf_spoil_increment_deg: float = 117,
    dummies: int = 8,
    readout_os: int = 2,
    system: System | None = None,
) -> PulseSequence:
    """
    Generates the 2D gradient echo sequence, see gradient_echo.py. Times are in
    us, lengths in mm. The default te_us has fat and water in phase at 3 T.

    Returns:
        PulseSequence: The created sequence data object.
    """
    return gradient_echo(
        n_x, n_y, fov_mm, slice_thickness_mm, te_us, tr_us, flip_deg,
        bandwidth_per_pixel, rf_duration_us, rf_tbw, read_spoil_cycles,
        slice_spoil_cycles,
        rf_spoil_increment_deg, dummies, readout_os, system,
        phase_spoil_cycles=phase_spoil_cycles)


if __name__ == "__main__":
    write(gre2d_generator(), __file__, "gre2d")
