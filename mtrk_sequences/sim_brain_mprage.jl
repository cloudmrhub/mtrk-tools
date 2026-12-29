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
using FFTW
using Random
using ImageView, Images
using KomaInterface
using NIfTI
using JSON
using CUDA

# ============================================================================
# Sequence and scanner
# ============================================================================
seq_file = joinpath(@__DIR__,"mprage.mtrk")
seq = KomaInterface.read_seq(seq_file)

mtrk = JSON.parsefile(seq_file)

# Scanner with the field strength and system limits of the mtrk file. A file
# without b0_T is for 2.89 T; other missing values keep the KomaMRI defaults. rf_dt_us, the spacing of the RF samples, is not
# KomaMRI's RF raster and stays unused.
limits = HardwareLimits(B0=2.89)
system = get(mtrk, "system", Dict())
for (key, fields, unit) in (("gmax_mTm",            (:Gmax,),             1e-3),  # T/m
                            ("slew_mTm_ms",         (:Smax,),             1.0),   # T/m/s
                            ("rf_ringdown_time_us", (:RF_ring_down_time,), 1e-6), # s
                            ("rf_dead_time_us",     (:RF_dead_time,),      1e-6),
                            ("adc_dead_time_us",    (:ADC_dead_time,),     1e-6),
                            ("grt_us",              (:GR_Δt, :DUR_Δt),     1e-6),
                            ("b0_T",                (:B0,),                1.0))  # T
    haskey(system, key) && foreach(f -> setproperty!(limits, f, system[key]*unit), fields)
end
sys = Scanner(limits=limits)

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
is_3T = abs(limits.B0 - 3) < 0.2 # "3 T" scanners are at 2.89 T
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
println("B0 = $(limits.B0) T: ", is_3T ? "T1 and T2 set to 3 T values" :
                                        "T1 and T2 of the phantom kept (1.5 T)")

# Only fat is off resonance, by -3.3 ppm; it appears shifted along the readout
obj.Δw .= 0
obj.Δw[fat] .= 2π * (-3.3e-6 * 42.577e6 * limits.B0)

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
# The readouts are in acquisition order: partitions (outer loop), lines; the
# dummy TRs have no ADC. Counter n of a loop is at k = n - size÷2.
cfg = mtrk["settings"]
Ny, Npar = mtrk["infos"]["pelines"], mtrk["infos"]["slices"] # encoded sizes
Nro = cfg["readout_os"]*cfg["base_resolution"]
# the echo is asymmetric: the first samples of the full readout are missing
Nacq = cfg["readout_os"]*(cfg["pre_echo"] + cfg["base_resolution"]÷2)
length(raw.profiles) == Ny*Npar ||
    error("$(length(raw.profiles)) readouts, expected $(Ny*Npar)")
acq = zeros(ComplexF32, Ny, Nro, Npar) # lines, readout, partitions
for partition in 1:Npar, line in 1:Ny
    acq[line, Nro-Nacq+1:Nro, partition] = raw.profiles[(partition-1)*Ny + line].data[:, 1]
end

# ============================================================================
# Fermi filter and Fourier transform
# ============================================================================
# Fermi filter against ringing from the edges of k-space. r is the distance from
# the k-space center, 1 at the edge along each axis.
fermi_radius = 0.9   # r at which the filter is 0.5
fermi_width  = 0.05  # width of the transition, smaller is sharper
# k = 0 is sample n/2+1 of the phase encoding directions; the readout samples lie
# symmetrically around it, at the middle of their dwell times. The missing part
# of the echo stays zero (zero filling).
ky = ((1:Ny)   .- (Ny÷2 + 1))   ./ (Ny/2)
kx = ((1:Nro)  .- (Nro + 1)/2)  ./ (Nro/2)
kz = ((1:Npar) .- (Npar÷2 + 1)) ./ (Npar/2)
r = [sqrt(y^2 + x^2 + z^2) for y in ky, x in kx, z in kz]
fermi = Float32.(1 ./ (1 .+ exp.((r .- fermi_radius) ./ fermi_width)))

# The slice centers of an even number of partitions lie half a partition off the
# grid of the Fourier transform: a linear phase along kz moves the grid onto them
nslices = cfg["partitions"]
shift = iseven(nslices) ? 0.5 : 0.0 # in partitions
kz_index = (0:Npar-1) .- Npar÷2
kspace = acq .* fermi .* reshape(ComplexF32.(cispi.(2 .* kz_index .* shift ./ Npar)), 1, 1, :)

# 2D transform in plane; along z the inverse transform, so that the slices are
# ordered from low to high z
image = fftshift(fft(kspace, (1,2)), (1,2))
image = fftshift(ifft(ifftshift(image, 3), 3), 3)
image = image[:, Nro÷4+1:3Nro÷4, :] # the readout is oversampled by 2, keep the central half

# ============================================================================
# Slice oversampling
# ============================================================================
# keep the partitions of the excited slab
first_slice = round(Int, -(nslices-1)/2 - shift) + Npar÷2 + 1
image = image[:, :, first_slice:first_slice+nslices-1]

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
