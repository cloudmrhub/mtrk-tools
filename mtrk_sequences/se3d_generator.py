################################################################################
### mtrk project - SDL file generator designing a spin echo 3D sequence          ###
### Version 0.2.0                                                            ###
### Anais Artiges and the mtrk project team at NYU                           ###
################################################################################
"""
3D Cartesian spin echo: slab-selective excitation and refocusing, partition
encoding in the outer loop, one phase-encoding line per TR.
"""

from spin_echo import spin_echo, write, System, PulseSequence


def se3d_generator(
    n_x: int = 128,
    n_y: int = 128,
    n_z: int = 6,
    fov_mm: float = 260,
    partition_thickness_mm: float = 5,
    te_us: int = 30000,
    tr_us: int = 50000,
    flip_exc_deg: int = 90,
    flip_ref_deg: int = 180,
    bandwidth_per_pixel: float = 781.25,
    rf_duration_us: int = 2560,
    rf_tbw: float = 6,
    crusher_cycles: float = 5,
    readout_os: int = 2,
    slab_factor: float = 1.0,
    slice_oversampling: float = 33.3,
    refocus_slab_factor: float = 2.0,
    system: System | None = None,
) -> PulseSequence:
    """
    Generates the 3D spin echo sequence. As in the MPRAGE, the excited slab is
    n_z partitions of partition_thickness_mm (times slab_factor), and
    slice_oversampling [%] more partitions are encoded, to be discarded after the
    reconstruction. The refocused slab is refocus_slab_factor times the excited
    one. Both pulses use the SLR design of the MPRAGE.

    rf_tbw is the time-bandwidth product of these pulses. crusher_cycles is the
    dephasing in cycles across a partition of each crusher and of the spoiler.

    Returns:
        PulseSequence: The created sequence data object.
    """
    return spin_echo(
        n_x, n_y, fov_mm, partition_thickness_mm, te_us, tr_us, flip_exc_deg,
        flip_ref_deg, bandwidth_per_pixel, rf_duration_us, rf_tbw,
        crusher_cycles, readout_os, system,
        n_partitions=n_z, slab_factor=slab_factor,
        slice_oversampling=slice_oversampling,
        refocus_slab_factor=refocus_slab_factor, rf_design="slr",
        measurement="se_3d",
        description="Spin Echo 3D Sequence")


# writes se3d.mtrk and se3d.seq next to this script
if __name__ == "__main__":
    write(se3d_generator(), __file__, "se3d")
