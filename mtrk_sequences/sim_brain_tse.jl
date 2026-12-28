# Simulation of the 2D T2 TSE sequence of tse_generator.py
# (write tse.mtrk with `python tse_generator.py`) with a receive coil array and
# a parallel imaging (GRAPPA) reconstruction.
#
# Usage: julia --project=<KomaInterface.jl> sim_brain_tse.jl [file.mtrk]
# Settings in the "Brain phantom" and "Receive coils" sections:
#   phantom_scale: in-plane size of the phantom relative to a head. The sequence
#                  has the field of view of a knee protocol (140 mm).
#   ss:            spin spacing in units of 0.5 mm (before the scaling)
#   ncoils:        number of receive coils
#
# The number of slices, the parallel imaging factor, the line ordering and the
# matrix sizes are read from the mtrk file. The slices are expected in the
# center of the phantom; with many slices the phantom grows accordingly.

# ============================================================================
# Packages
# ============================================================================
using KomaMRI
using FFTW
using LinearAlgebra
using Random
using ImageView, Images
using KomaInterface
using NIfTI
using JSON
using CUDA

# ============================================================================
# Sequence and scanner
# ============================================================================
seq_file = isempty(ARGS) ? joinpath(@__DIR__,"tse.mtrk") : abspath(ARGS[1])
seq = KomaInterface.read_seq(seq_file)

mtrk = JSON.parsefile(seq_file)

# Scanner with the system limits of the mtrk file (values the file does not have
# keep the KomaMRI defaults).
limits = HardwareLimits()
system = get(mtrk, "system", Dict())
for (key, fields, unit) in (("gmax_mTm",            (:Gmax,),             1e-3),  # T/m
                            ("slew_mTm_ms",         (:Smax,),             1.0),   # T/m/s
                            ("rf_ringdown_time_us", (:RF_ring_down_time,), 1e-6), # s
                            ("rf_dead_time_us",     (:RF_dead_time,),      1e-6),
                            ("adc_dead_time_us",    (:ADC_dead_time,),     1e-6),
                            ("grt_us",              (:GR_Δt, :DUR_Δt),     1e-6),
                            ("b0_T",                (:B0, ),                  1))
    haskey(system, key) && foreach(f -> setproperty!(limits, f, system[key]*unit), fields)
end

# ============================================================================
# Receive coils
# ============================================================================
# birdcage-like array around the object, radius and half length in meters
ncoils = 8
receiver = BirdcageCoilSens(ncoils=ncoils, radius=0.11, L=0.15)
sys = Scanner(limits=limits, receiver=receiver)

# ============================================================================
# Sequence structure, read from the file
# ============================================================================
cfg = mtrk["settings"]
accel, nshots, etl = cfg["accel"], cfg["shots"], cfg["etl"]
n_a, pe_start      = cfg["n_a"], cfg["pe_start"]
n_pe, n_y_fov      = cfg["pe_lines"], cfg["pe_lines_fov"]
base_res           = cfg["base_resolution"]
ref_lines, ref_center = cfg["ref_lines"], cfg["ref_center_line"]
nslices = mtrk["infos"]["slices"]
spacing = cfg["slice_spacing_um"]*1e-6 # m

# ============================================================================
# Brain phantom
# ============================================================================
phantom_scale = 0.6
ss = [1,1,1]
center, dz_mm = 180, 0.5 # slice index at z = 0 and slice spacing of the stored phantom
margin_mm = 3.5          # beyond the outer slice centers, for the slice profiles
half = round(Int, ((nslices-1)/2*spacing*1e3 + margin_mm)/dz_mm)
obj = brain_phantom3D(ss=ss, start_end=[center - half, center + half])

# head in the field of view of a knee: scaled in plane, not through the slices.
# The phase encoding (y) goes left-right, the readout (x) front-back, so that
# the longer axis of the head is along the readout.
x, y = phantom_scale .* obj.x, phantom_scale .* obj.y
if maximum(y) - minimum(y) > maximum(x) - minimum(x)
    x, y = y, x
end
obj.x .= x
obj.y .= y
# Spins on a regular grid through the slice rephase some of the echo pathways
# which the crushers cancel in a continuous object (stripes along the readout).
# They are therefore shifted by random amounts within their grid cell.
obj.z .+= (rand(MersenneTwister(1), length(obj)) .- 0.5) .* (ss[3]*dz_mm*1e-3)

# ============================================================================
# Relaxation times and off-resonance
# ============================================================================
# The relaxation times of the phantom are those at 1.5 T. For a 3 T system they
# are replaced. The T2 values of grey matter, white matter and muscle are those
# of Stanisz et al. (Magn Reson Med 2005); CSF, fat and skin keep the phantom's T2.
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

# Only fat is off resonance, on the frequency of the fat saturation pulse
obj.Δw .= 0
obj.Δw[fat] .= 2π * (-3.3e-6 * 42.577e6 * limits.B0)

println("$(length(obj)) spins, $nslices slices, $ncoils coils, ",
        "acceleration $accel, $(round(Int, sum(seq.DUR))) s of sequence")

# ============================================================================
# Simulation
# ============================================================================
sim_params = KomaMRICore.default_sim_params()
sim_params["Nthreads"] = 8
raw = simulate(obj, seq, sys; sim_params)

# ============================================================================
# Sorting into k-space
# ============================================================================
# The profiles are in acquisition order: the reference scan (slice, line), then
# shot, slice, echo (dummies have no ADC). The odd slices come first.
slice_of(slot) = mod(2slot + 1, 2(nslices÷2) + 1) # 0-based, from low to high z

# acquired line i of echo e and shot s (all 0-based), see line_index() of
# tse_generator.py; the phase encoding line is accel*i
nacq, n_b = nshots*etl, nshots - n_a
function line_index(e, s)
    i = s < n_a ? pe_start + e*n_a + s : pe_start - (e+1)*n_b + (s - n_a)
    low = -(nacq÷2)
    return mod(i - low, nacq) + low
end

nref = accel > 1 ? nslices*ref_lines : 0
length(raw.profiles) == nref + nshots*nslices*etl ||
    error("$(length(raw.profiles)) readouts, expected $(nref + nshots*nslices*etl)")
nro = 2*base_res # readout samples with oversampling

# reference scan: lines, readout, coils, slices
nro_ref = accel > 1 ? size(raw.profiles[1].data, 1) : 0
ref = zeros(ComplexF32, ref_lines, nro_ref, ncoils, nslices)
profile = 0
if accel > 1
    for slot in 0:nslices-1, r in 0:ref_lines-1
        global profile += 1
        # line ref_center - r, stored from the lowest line upwards
        ref[ref_lines - r, :, :, slice_of(slot)+1] = raw.profiles[profile].data
    end
end

# imaging scan: row n_pe÷2+1 is k = 0
kspace = zeros(ComplexF32, n_pe, nro, ncoils, nslices)
for shot in 0:nshots-1, slot in 0:nslices-1, e in 0:etl-1
    global profile += 1
    row = accel*line_index(e, shot) + n_pe÷2 + 1
    kspace[row, :, :, slice_of(slot)+1] = raw.profiles[profile].data
end

# ============================================================================
# GRAPPA
# ============================================================================
# Each missing line is a linear combination of the neighbouring acquired lines of
# all coils. The weights are fitted to the reference scan (per slice), which has
# the same line and sample spacing as the imaging scan.
function grappa(kspace, ref, accel; source_lines=-1:2, source_samples=-2:2, λ=1e-4)
    ny, nx, nc = size(kspace)
    nyr, nxr = size(ref)
    filled = copy(kspace)
    acquired(row) = mod(row - 1 - ny÷2, accel) == 0
    for t in 1:accel-1
        # offsets of the sources from the target line
        dy = [accel*l - t for l in source_lines]
        ys = 1-minimum(dy):nyr-maximum(dy)
        xs = 1-minimum(source_samples):nxr-maximum(source_samples)
        A = [ref[y+d, x+s, c] for y in ys for x in xs
                              for d in dy, s in source_samples, c in 1:nc]
        A = reshape(permutedims(reshape(A, length(dy)*length(source_samples)*nc, :)),
                    length(ys)*length(xs), :)
        B = [ref[y, x, c] for c in 1:nc for y in ys for x in xs] # order of A
        B = reshape(B, :, nc)
        # regularized least squares
        M = A'A
        weights = (M + λ*real(tr(M))/size(M,1)*I) \ (A'B)
        for row in 1:ny
            (!acquired(row) && acquired(row - t)) || continue
            S = zeros(ComplexF32, nx, length(dy), length(source_samples), nc)
            for (i, d) in enumerate(dy), (j, s) in enumerate(source_samples)
                1 <= row+d <= ny || continue # zero outside of k-space
                for x in 1:nx
                    1 <= x+s <= nx && (S[x, i, j, :] = kspace[row+d, x+s, :])
                end
            end
            filled[row, :, :] = reshape(S, nx, :) * weights
        end
    end
    return filled
end

if accel > 1
    for slice in 1:nslices
        kspace[:, :, :, slice] = grappa(kspace[:, :, :, slice], ref[:, :, :, slice], accel)
    end
end

# ============================================================================
# Reconstruction
# ============================================================================
# Fermi filter against ringing from the edges of k-space. r is the distance from
# the k-space center, 1 at the edge along each axis.
fermi_radius = 0.9   # r at which the filter is 0.5
fermi_width  = 0.05  # width of the transition, smaller is sharper
ky = ((1:n_pe) .- (n_pe÷2 + 1)) ./ (n_pe/2)
kx = ((1:nro)  .- (nro + 1)/2)  ./ (nro/2)
r = [sqrt(y^2 + x^2) for y in ky, x in kx]
fermi = Float32.(1 ./ (1 .+ exp.((r .- fermi_radius) ./ fermi_width)))

# zero-fill the phase encoding direction to square pixels
npe = round(Int, n_pe*base_res/n_y_fov)
kzf = zeros(ComplexF32, npe, nro, ncoils, nslices)
kzf[(1:n_pe) .+ (npe÷2 - n_pe÷2), :, :, :] .= kspace .* fermi

images = fftshift(fft(kzf, (1,2)), (1,2))
# remove the oversampling in both directions
rows = (1:base_res) .+ (npe÷2 - base_res÷2)
cols = (1:base_res) .+ (nro÷2 - base_res÷2)
images = images[rows, cols, :, :]
image = sqrt.(dropdims(sum(abs2, images; dims=3); dims=3)) # root sum of squares

# ============================================================================
# Display and save
# ============================================================================
vol_norm = Float32.(image) ./ maximum(image)
ImageView.imshow(vol_norm; canvassize=(800,800))

# Save the reconstructed image as a NIfTI file, named after the sequence
seq_name = splitext(basename(seq_file))[1]
nifti_path = joinpath(@__DIR__, "$(seq_name)_kspace.nii.gz")
niwrite(nifti_path, NIVolume(abs.(kspace)))
nifti_path = joinpath(@__DIR__, "$(seq_name)_kspacephase.nii.gz")
niwrite(nifti_path, NIVolume(angle.(kspace)))
nifti_path = joinpath(@__DIR__, "$seq_name.nii.gz")
niwrite(nifti_path, NIVolume(Float32.(image)))
println("Saved reconstructed image to $nifti_path")
