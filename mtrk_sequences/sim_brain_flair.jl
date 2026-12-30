# Simulation of the 2D T2-FLAIR TSE sequence of flair_generator.py
# (write flair.mtrk with `python flair_generator.py`) and a basic reconstruction.
#
# Usage: julia --project=<KomaInterface.jl> sim_brain_flair.jl
# Settings in the "Brain phantom" section:
#   sim_slices: number of central slices the phantom covers (default: all of them).
#               The whole sequence is simulated in any case; fewer slices mean
#               fewer spins and a faster simulation. The other slices stay empty.
#   ss:         spin spacing in units of 0.5 mm (2 is 1 mm)
#   us:         upsampling, divides the spin spacing (2 halves it)
#
# The spins are shifted randomly within their grid cells through the slice. On a
# regular grid, signal which the crushers cancel in a continuous object does not
# cancel and shows up as stripes along the readout.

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
seq_file = joinpath(@__DIR__,"flair.mtrk")
seq = KomaInterface.read_seq(seq_file)

# the sections of the mtrk file
mtrk = seq.DEF["mtrk"]

# the simulation only takes the field strength from the scanner's limits
B0 = seq.DEF["B0"]
sys = Scanner(limits=HardwareLimits(B0=B0))

# ============================================================================
# Sequence structure, read from the file
# ============================================================================
# first loop in a block which runs `name`
loop_range(block, name) = only(s["range"] for s in mtrk["instructions"][block]["steps"]
                               if s["action"] == "loop" && s["steps"][1]["block"] == name)
nconc  = loop_range("main", "block_concat")        # interleaved concatenations
nshots = loop_range("block_concat", "block_TR")    # echo trains per slice
nper   = loop_range("block_TR", "block_TSE")       # slices per TR
etl    = count(s -> s["action"] == "adc", mtrk["instructions"]["block_TSE"]["steps"])
nslices = mtrk["infos"]["slices"]
nlines  = seq.DEF["Ny"]
# slice spacing, from the frequency offset per slice and the slice gradient
hz_per_slice = parse(Float64, match(r"int\(([\d.]+)\*",
                     mtrk["equations"]["equation_freq_exc"]["equation"])[1])
spacing = hz_per_slice / (42.577e6 * mtrk["objects"]["grad_slice_exc"]["amplitude"]*1e-3) # m

# ============================================================================
# Brain phantom
# ============================================================================
# 3D brain phantom around the slices: spins every ss/us*0.5 mm along each axis
# (a spacing finer than the pixel size is better, but the simulation time grows
# with the number of spins), through the slices to resolve the slice profiles
sim_slices = nslices
ss = [1,1,1]
us = [1,1,1]
(0 < sim_slices ≤ nslices && iseven(nslices - sim_slices)) ||
    error("slices has to be at most $nslices and leave an even number of slices out")
center, dz_mm = 180, 0.5 # slice index at z = 0 and slice spacing of the stored phantom
half = round(Int, (sim_slices+0.3)*spacing*1e3/2/dz_mm)
obj = brain_phantom3D(ss=ss, us=us, start_end=[center - half, center + half])
# shift each spin randomly within its grid cell through the slice, with a fixed
# seed so that runs can be compared
Δz = dz_mm*1e-3 * ss[3]/us[3] # cell size through the slice [m]
obj.z .+= (rand(MersenneTwister(1), length(obj)) .- 0.5) .* Δz

# ============================================================================
# Relaxation times and off-resonance
# ============================================================================
# The relaxation times of the phantom are those at 1.5 T. For a 3 T system they
# are replaced; FLAIR depends on T1, as CSF is only nulled by TI = 2.5 s with its
# 3 T value. The T2 values of grey matter, white matter and muscle are those of
# Stanisz et al. (Magn Reson Med 2005); CSF, fat and skin keep the phantom's T2.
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

# Only fat is off resonance, on the frequency of the fat saturation pulse
obj.Δw .= 0
obj.Δw[fat] .= 2π * (-3.3e-6 * 42.577e6 * B0)

println("$(length(obj)) spins, $sim_slices of $nslices slices, ",
        "$(round(Int, sum(seq.DUR))) s of sequence")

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
nro = size(raw.profiles[1].data, 1)
# the sorted k-space, saved below
acq = cartesian_kspace(raw, nro, nlines, nslices; is3D=false)

data = fermi_filter!(deepcopy(raw))
# more lines than acquired, to square pixels (the FOV is square)
phase_matrix!(data, max(nlines, seq.DEF["Nx"]))
image = reconstruct_images(data)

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
