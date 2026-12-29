# Simulation of the 2D multislice spin echo sequence of se2dms_generator.py
# (write se2dms.mtrk with `python se2dms_generator.py`) and a basic reconstruction.
#
# Usage: julia --project=<KomaInterface.jl> sim_brain_se2dms.jl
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
seq_file = joinpath(@__DIR__,"se2dms.mtrk")
seq = KomaInterface.read_seq(seq_file)
# the sections of the mtrk file
mtrk = seq.DEF["mtrk"]

# the simulation only takes the field strength from the scanner's limits
B0 = seq.DEF["B0"]
sys = Scanner(limits=HardwareLimits(B0=B0))

# ============================================================================
# Brain phantom
# ============================================================================
# the slices of the 3D brain phantom, one slice thickness beyond the outer ones
# for their profiles; spins every 1 mm
thickness_mm = 1e3*seq.DEF["FOV"][3]
nslices = mtrk["infos"]["slices"]
ss = [1,1,1]
center, dz_mm = 180, 0.5 # slice index at z = 0 and slice spacing of the stored phantom
half = round(Int, (nslices/2 + 1)*thickness_mm/dz_mm)
obj = brain_phantom3D(ss=ss, start_end=[center - half, center + half])
# shift each spin randomly within its grid cell through the slice, with a fixed
# seed. On a regular grid the crushers would not dephase as in a real object.
obj.z .+= (rand(MersenneTwister(1), length(obj)) .- 0.5) .* (ss[3]*dz_mm*1e-3)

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
raw = simulate(obj, seq, sys; sim_params)

# ============================================================================
# Reconstruction
# ============================================================================
# one readout per line and slice: lines (outer loop), then the slices of a TR,
# the odd ones first
n_pe = seq.DEF["Ny"]
base_res = seq.DEF["Nx"]
nro = mtrk["settings"]["readout_os"]*base_res # samples with oversampling
length(raw.profiles) == n_pe*nslices ||
    error("$(length(raw.profiles)) readouts, expected $(n_pe*nslices)")
kspace = zeros(ComplexF32, n_pe, nro, nslices)
order = [1:2:nslices; 2:2:nslices] # slices, from low to high z
for line in 1:n_pe, (shot, slice) in enumerate(order)
    kspace[line, :, slice] = raw.profiles[(line-1)*nslices + shot].data[:, 1]
end

image = fftshift(fft(kspace, (1,2)), (1,2)) # 2D transform of each slice
# remove the readout oversampling
image = abs.(image[:, (1:base_res) .+ (nro - base_res)÷2, :])

# ============================================================================
# Display and save
# ============================================================================
ImageView.imshow(Float32.(image ./ maximum(image)); canvassize=(800,800))

# Save the reconstructed images as a NIfTI file, named after the sequence
seq_name = splitext(basename(seq_file))[1]
nifti_path = joinpath(@__DIR__, "$seq_name.nii.gz")
niwrite(nifti_path, NIVolume(Float32.(image)))
println("Saved reconstructed image to $nifti_path")
