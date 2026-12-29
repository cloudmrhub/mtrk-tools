# Simulation of the 3D gradient echo sequence of gre3d_generator.py
# (write gre3d.mtrk with `python gre3d_generator.py`) and a basic reconstruction.
#
# As sim_brain_gre3d.jl, but with forced spoiling: the transverse magnetization
# is scaled down before each RF pulse, because the limited number of spins does
# not let the spoiler gradients dephase it completely.
#
# Usage: julia --project=<KomaInterface.jl> sim_brain_gre3d_forced_spoil.jl
#
# The matrix size and the slice geometry are read from the mtrk file.

using KomaMRI
using FFTW
using Random
using ImageView, Images
using KomaInterface
using NIfTI
using CUDA

# ============================================================================
# Sequence and scanner
# ============================================================================
seq_file = joinpath(@__DIR__,"gre3d.mtrk")
seq = KomaInterface.read_seq(seq_file)
# the sections of the mtrk file
mtrk = seq.DEF["mtrk"]

# the simulation only takes the field strength from the scanner's limits
B0 = seq.DEF["B0"]
sys = Scanner(limits=HardwareLimits(B0=B0))

# ============================================================================
# Brain phantom
# ============================================================================
# the encoded slab of the 3D brain phantom, which holds the edges of the excited
# one, and 4 mm beyond it on both sides; spins every 1 mm
slab_mm = 1e3*seq.DEF["FOV"][3]
ss = [2,2,2]
center, dz_mm = 180, 0.5 # slice index at z = 0 and slice spacing of the stored phantom
half = round(Int, (slab_mm/2 + 4)/dz_mm)
obj = brain_phantom3D(ss=ss, start_end=[center - half, center + half])
# shift each spin randomly within its grid cell, with a fixed seed. On a regular
# grid the spoiler gradients would not dephase as in a real object.
rng = MersenneTwister(1)
for (position, cell) in zip((obj.x, obj.y, obj.z), ss .* dz_mm .* 1e-3)
    position .+= (rand(rng, length(obj)) .- 0.5) .* cell
end

# ============================================================================
# Relaxation times and off-resonance
# ============================================================================
# The relaxation times of the phantom are those at 1.5 T. For a 3 T system they
# are replaced.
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

# Only fat is off resonance, by -3.3 ppm; it appears shifted along the readout
obj.Δw .= 0
obj.Δw[fat] .= 2π * (-3.3e-6 * 42.577e6 * B0)

println("$(length(obj)) spins, $(round(Int, sum(seq.DUR))) s of sequence")

# ============================================================================
# Simulation
# ============================================================================
sim_params = KomaMRICore.default_sim_params()
sim_params["Nthreads"] = 8

# Callback that scales the transverse magnetization by `keep` (0: ideal spoiling)
# at the end of the simulation block that precedes each RF pulse. It acts before
# every RF pulse, so it only suits sequences whose pulses are all excitations: it
# would remove the signal of a spin echo before its refocusing pulse.
forced_spoiling(keep) = KomaMRICore.Callback(1, (progress, blocks, data, params) -> begin
    b = progress.block
    if b < length(blocks.parts) && blocks.excitation_bool[b+1] && !blocks.excitation_bool[b]
        data.Xt.xy .*= keep
    end
    return nothing
end)

raw = simulate(obj, seq, sys; sim_params, callbacks=(forced_spoiling(0.333),))

# ============================================================================
# Reconstruction
# ============================================================================
# one readout per phase-encoding line (the dummy TRs have none): partitions (outer loop), lines
n_pe, n_z = seq.DEF["Ny"], seq.DEF["Nz"]
base_res = seq.DEF["Nx"]
nro = mtrk["settings"]["readout_os"]*base_res # samples with oversampling
length(raw.profiles) == n_pe*n_z ||
    error("$(length(raw.profiles)) readouts, expected $(n_pe*n_z)")
kspace = zeros(ComplexF32, n_pe, nro, n_z)
for part in 1:n_z, line in 1:n_pe
    kspace[line, :, part] = raw.profiles[(part-1)*n_pe + line].data[:, 1]
end

# The centers of an even number of partitions lie half a partition off the grid
# of the Fourier transform: a linear phase along kz moves the grid onto them
n_keep = mtrk["settings"]["partitions"] # without the oversampling
shift = iseven(n_keep) ? 0.5 : 0.0 # in partitions
kz_index = (0:n_z-1) .- n_z÷2
kspace .*= reshape(ComplexF32.(cispi.(2 .* kz_index .* shift ./ n_z)), 1, 1, :)

# 2D transform in plane; along z the inverse transform, so that the partitions
# are ordered from low to high z
image = fftshift(fft(kspace, (1,2)), (1,2))
image = fftshift(ifft(ifftshift(image, 3), 3), 3)
# remove the readout oversampling
image = abs.(image[:, (1:base_res) .+ (nro - base_res)÷2, :])
# and the partition oversampling
first_part = round(Int, -(n_keep-1)/2 - shift) + n_z÷2 + 1
image = image[:, :, first_part:first_part+n_keep-1]

# ============================================================================
# Display and save
# ============================================================================
ImageView.imshow(Float32.(image ./ maximum(image)); canvassize=(800,800))

# Save the reconstructed images as a NIfTI file, named after the sequence
seq_name = splitext(basename(seq_file))[1]
nifti_path = joinpath(@__DIR__, "$(seq_name)_forced_spoil.nii.gz")
niwrite(nifti_path, NIVolume(Float32.(image)))
println("Saved reconstructed image to $nifti_path")
