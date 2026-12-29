"""
3D spoiled Cartesian gradient echo (FLASH), T1-weighted at 3 T: slab-selective excitation and
partition encoding.
"""

from gradient_echo import gradient_echo, System, PulseSequence
from spin_echo import write


def gre3d_generator(
    n_x: int = 128,
    n_y: int = 128,
    n_z: int = 16,
    fov_mm: float = 260,
    partition_thickness_mm: float = 3,
    te_us: int = 3800,
    tr_us: int = 9800,
    flip_deg: float = 9,
    bandwidth_per_pixel: float = 311,
    rf_duration_us: int = 1280,
    rf_tbw: float = 6,
    read_spoil_cycles: float = 1,
    slice_spoil_cycles: float = 2,
    phase_spoil_cycles: float = 0,
    rf_spoil_increment_deg: float = 117,
    dummies: int = 128,
    readout_os: int = 2,
    slice_oversampling: float = 33.3,
    system: System | None = None,
) -> PulseSequence:
    """
    Generates the 3D gradient echo sequence, see gradient_echo.py. Times are in
    us, lengths in mm. The default te_us has fat and water in phase at 3 T.

    Returns:
        PulseSequence: The created sequence data object.
    """
    return gradient_echo(
        n_x, n_y, fov_mm, partition_thickness_mm, te_us, tr_us, flip_deg,
        bandwidth_per_pixel, rf_duration_us, rf_tbw, read_spoil_cycles,
        slice_spoil_cycles,
        rf_spoil_increment_deg, dummies, readout_os, system,
        n_partitions=n_z, slice_oversampling=slice_oversampling,
        phase_spoil_cycles=phase_spoil_cycles)


if __name__ == "__main__":
    write(gre3d_generator(), __file__, "gre3d")
