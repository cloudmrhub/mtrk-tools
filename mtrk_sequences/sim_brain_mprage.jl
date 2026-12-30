# Simulation of the 3D T1 MPRAGE sequence of mprage_generator.py
# (write mprage.mtrk with `python mprage_generator.py`) and a basic reconstruction.
#
# Usage: julia --project=<KomaInterface.jl> sim_brain_mprage.jl
#
# The matrix size, the number of partitions and the asymmetric echo are read
# from the mtrk file.

# ============================================================================
# Packages
# ============================================================================
using KomaMRI
using Random
using ImageView, Images
using KomaInterface
using NIfTI
using CUDA
include(joinpath(@__DIR__, "recon_helpers.jl"))

# ============================================================================
# Sequence and scanner
# ============================================================================
seq_file = joinpath(@__DIR__,"mprage.mtrk")
seq = KomaInterface.read_seq(seq_file)

# the sections of the mtrk file
mtrk = seq.DEF["mtrk"]

# the simulation only takes the field strength from the scanner's limits
B0 = seq.DEF["B0"]
sys = Scanner(limits=HardwareLimits(B0=B0))

# ============================================================================
# Brain phantom
# ============================================================================
# 3D brain phantom: spins every ss*0.5 mm (the pixels are 1 mm), 4 mm beyond the
# excited slab on both sides for the edges of its profile
slab_mm = only(o["thickness"] for o in values(mtrk["objects"]) if get(o, "purpose", "") == "excitation")
ss = [1,1,1]
us = [2,2,2]
center, dz_mm = 180, 0.5 # slice index at z = 0 and slice spacing of the stored phantom
half = round(Int, (slab_mm/2 + 4)/dz_mm)
obj = brain_phantom3D(ss=ss, us=us, start_end=[center - half, center + half])
# shift each spin randomly within its grid cell through the slab, with a fixed
# seed. On a regular grid the spoilers, which wind whole cycles from one spin to
# the next, would have no effect.
Δz = dz_mm*1e-3 * ss[3] # cell size through the slab [m]
obj.z .+= (rand(MersenneTwister(1), length(obj)) .- 0.5) .* Δz

# ============================================================================
# Relaxation times and off-resonance
# ============================================================================
# The relaxation times of the phantom are those at 1.5 T. For a 3 T system they
# are replaced, which changes the T1 contrast at the TI of the sequence. The T2
# values of grey matter, white matter and muscle are those of Stanisz et al.
# (Magn Reson Med 2005); CSF, fat and skin keep the phantom's T2.
is_3T = abs(B0 - 3) < 0.2 # "3 T" scanners are at 2.89 T
fat = isapprox.(obj.T1, 0.35; atol=1e-3) # found before T1 changes
if is_3T
    # tissues are recognized by their 1.5 T value of T1
    for (t1_15T, t1_3T, t2_3T) in ((2.569, 4.2,  0.329),  # CSF
                                   (0.833, 1.35, 0.099),  # grey matter
                                   (0.5,   0.85, 0.069),  # white matter
                                   (0.35,  0.38, 0.070),  # fat
                                   (0.9,   1.2,  0.050),  # muscle
                                   (0.569, 0.8,  0.329))  # skin
        tissue = isapprox.(obj.T1, t1_15T; atol=1e-3)
        obj.T1[tissue] .= t1_3T
        obj.T2[tissue] .= t2_3T
    end
end
println("B0 = $(B0) T: ", is_3T ? "T1 and T2 set to 3 T values" :
                                        "T1 and T2 of the phantom kept (1.5 T)")

# Only fat is off resonance, by -3.3 ppm; it appears shifted along the readout
obj.Δw .= 0
obj.Δw[fat] .= 2π * (-3.3e-6 * 42.577e6 * B0)

println("$(length(obj)) spins, $(round(Int, sum(seq.DUR))) s of sequence")

# ============================================================================
# Simulation
# ============================================================================
# Define simulation parameters and perform simulation
sim_params = KomaMRICore.default_sim_params()
sim_params["Nthreads"] = 8
raw = simulate(obj, seq, sys; sim_params)

# ============================================================================
# Reconstruction
# ============================================================================
cfg = mtrk["settings"]
nslices = cfg["partitions"]              # without the oversampling
dz = 1e-3*mtrk["infos"]["dz"]            # partition thickness [m]

# the sorted k-space, saved below; the missing part of the asymmetric echo is zero
acq = cartesian_kspace(raw, cfg["readout_os"]*seq.DEF["Nx"], seq.DEF["Ny"],
                       seq.DEF["Nz"]; is3D=true)

data = fermi_filter!(deepcopy(raw))
half_partition_shift!(data, nslices, dz)
image = keep_partitions(reconstruct_images(data), nslices)

# ============================================================================
# Display and save
# ============================================================================
vol_norm = Float32.(abs.(image)) ./ maximum(abs.(image))
ImageView.imshow(vol_norm; canvassize=(800,800))

# Save the reconstructed image as a NIfTI file, named after the sequence
seq_name = splitext(basename(seq_file))[1]
nifti_path = joinpath(@__DIR__, "$(seq_name)_kspace.nii.gz")
niwrite(nifti_path, NIVolume(abs.(acq)))
nifti_path = joinpath(@__DIR__, "$(seq_name)_kspacephase.nii.gz")
niwrite(nifti_path, NIVolume(angle.(acq)))
nifti_path = joinpath(@__DIR__, "$seq_name.nii.gz")
niwrite(nifti_path, NIVolume(abs.(image)))
println("Saved reconstructed image to $nifti_path")
