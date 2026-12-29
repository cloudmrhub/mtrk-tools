# Simulation of the 2D gradient echo sequence of gre2d_generator.py
# (write gre2d.mtrk with `python gre2d_generator.py`) and a basic reconstruction.
#
# As sim_brain_gre2d.jl, but the spoiling is forced: the transverse magnetization
# is scaled down before each RF pulse, because the limited number of spins does
# not let the spoiler gradients dephase it completely.
#
# Usage: julia --project=<KomaInterface.jl> sim_brain_gre2d_forced_spoil.jl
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
seq_file = joinpath(@__DIR__,"gre2d.mtrk")
seq = KomaInterface.read_seq(seq_file)
# the sections of the mtrk file
mtrk = seq.DEF["mtrk"]

# the simulation only takes the field strength from the scanner's limits
B0 = seq.DEF["B0"]
sys = Scanner(limits=HardwareLimits(B0=B0))

# ============================================================================
# Brain phantom
# ============================================================================
# one slice of the 3D brain phantom, one slice thickness to both sides of z = 0
# for the edges of the slice profile; spins every 1 mm in plane, 0.5 mm through
thickness_mm = 1e3*seq.DEF["FOV"][3]
ss = [1,1,1]
us = [1,1,1]
center, dz_mm = 180, 0.5 # slice index at z = 0 and slice spacing of the stored phantom
half = round(Int, thickness_mm/dz_mm)
obj = brain_phantom3D(ss=ss, us=us, start_end=[center - half, center + half])
# shift each spin randomly within its grid cell, with a fixed seed. On a regular
# grid the spoiler gradients would not dephase as in a real object.
rng = MersenneTwister(1)
for (position, cell) in zip((obj.x, obj.y, obj.z), ss ./ us .* dz_mm .* 1e-3)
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
forced_spoiling(keep=0) = KomaMRICore.Callback(1, (progress, blocks, data, params) -> begin
    b = progress.block
    if b < length(blocks.parts) && blocks.excitation_bool[b+1] && !blocks.excitation_bool[b]
        data.Xt.xy .*= keep
    end
    return nothing
end)

raw = simulate(obj, seq, sys; sim_params, callbacks=(forced_spoiling(0.5),))

# ============================================================================
# Reconstruction
# ============================================================================
# one readout per phase-encoding line (the dummy TRs have none), from the lowest to the highest line
n_pe = seq.DEF["Ny"]
base_res = seq.DEF["Nx"]
nro = mtrk["settings"]["readout_os"]*base_res # samples with oversampling
length(raw.profiles) == n_pe ||
    error("$(length(raw.profiles)) readouts, expected $n_pe")
kspace = zeros(ComplexF32, n_pe, nro)
for line in 1:n_pe
    kspace[line, :] = raw.profiles[line].data[:, 1]
end

image = fftshift(fft(kspace))
# remove the readout oversampling
image = abs.(image[:, (1:base_res) .+ (nro - base_res)÷2])

# ============================================================================
# Display and save
# ============================================================================
ImageView.imshow(Float32.(image ./ maximum(image)); canvassize=(800,800))

# Save the reconstructed image as a NIfTI file, named after the sequence
seq_name = splitext(basename(seq_file))[1]
nifti_path = joinpath(@__DIR__, "$(seq_name)_forced_spoil.nii.gz")
niwrite(nifti_path, NIVolume(Float32.(reshape(image, size(image)..., 1))))
println("Saved reconstructed image to $nifti_path")
