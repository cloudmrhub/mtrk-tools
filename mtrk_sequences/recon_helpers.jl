# Steps before and after KomaMRI's reconstruct_with_labels, shared by the
# simulation scripts. The functions ending in ! change the raw data: give them a
# copy (deepcopy) if the data is needed afterwards.

using KomaMRI

# rows along the phase and columns along the readout direction, with x and y
# decreasing, as in the figures of the sequences
orient(image) = circshift(reverse(permutedims(image, (2,1,3)), dims=(1,2)), (1,1,0))

"""
Magnitude images (rows, columns, slices or partitions), the slices from low to
high z. The samples are placed by their k-space trajectory and the readout
oversampling is removed. Several receive coils are combined as root sum of squares. ny keeps the
central ny pixels along the phase direction (to remove phase oversampling).
"""
function reconstruct_images(raw; ny=nothing)
    result = reconstruct_with_labels(raw)
    # x, y, z, echo, coil, repetition
    volumes = [sqrt.(dropdims(sum(abs2, Array(entry.image)[:, :, :, 1, :, 1]; dims=4); dims=4))
               for entry in result.images if entry.labels.ROLE === :imaging]
    image = cat(volumes...; dims=3)
    if ny !== nothing
        image = image[:, (1:ny) .+ (size(image, 2)÷2 - ny÷2), :]
    end
    return orient(image)
end

"""
Raw data with every line of a 2D Cartesian k-space (lines, readout, coils,
slices), for example after filling in the lines skipped by parallel imaging. The
line ny÷2+1 is k = 0; the slices are ordered from low to high z. The headers and
the readout trajectory are those of the profile template.
"""
function complete_raw(raw, template, kspace)
    ny, _, _, nslices = size(kspace)
    full = deepcopy(raw)
    # KomaMRI scales the trajectory by the recon size, which it rounds up to even
    matrix = raw.params["reconSize"][2]
    empty!(full.profiles)
    for slice in 1:nslices, line in 1:ny
        p = deepcopy(template)
        p.traj[2, :] .= Float32((line - 1 - ny÷2)/matrix)
        p.data = ComplexF32.(kspace[line, :, :, slice])
        p.head.idx.kspace_encode_step_1 = line - 1
        p.head.idx.slice = slice - 1
        push!(full.profiles, p)
    end
    return full
end

"""
The centers of an even number of kept partitions lie half a partition dz [m] off
the grid of the reconstruction: a linear phase along kz moves the grid onto them.
"""
function half_partition_shift!(raw, n_keep, dz)
    isodd(n_keep) && return raw
    scale = raw.params["userParameters"]["KomaTrajectoryScaleZ"]
    for p in raw.profiles
        p.data .*= ComplexF32.(cispi.(2 .* p.traj[3, :] .* scale .* dz/2))
    end
    return raw
end

"The partitions of the excited slab, without the oversampled ones"
function keep_partitions(image, n_keep)
    shift = iseven(n_keep) ? 0.5 : 0.0 # in partitions
    first = round(Int, -(n_keep-1)/2 - shift) + size(image, 3)÷2 + 1
    return image[:, :, first:first+n_keep-1]
end

"""
Fermi filter against ringing from the edges of k-space. r is the distance from the
k-space center, 1 at the edge along each axis; the filter is 0.5 at radius.
"""
function fermi_filter!(raw; radius=0.9, width=0.05)
    for p in raw.profiles
        r = 2 .* sqrt.(vec(sum(abs2, p.traj; dims=1)))
        p.data .*= Float32.(1 ./ (1 .+ exp.((r .- radius) ./ width)))
    end
    return raw
end

"Reconstructs ny pixels along y in the same FOV, which zero-fills k-space"
function phase_matrix!(raw, ny)
    factor = raw.params["reconSize"][2] / ny
    for p in raw.profiles
        p.traj[2, :] .*= Float32(factor)
    end
    raw.params["userParameters"]["KomaTrajectoryScaleY"] /= factor
    raw.params["reconSize"][2] = raw.params["encodedSize"][2] = ny
    return raw
end

"""
The k-space samples of Cartesian raw data sorted into an array (lines, readout,
partitions or slices). nro readout samples (with oversampling), ny lines, and nz
encoded partitions (3D) or slices (2D); samples not acquired stay zero.
"""
function cartesian_kspace(raw, nro, ny, nz; is3D)
    kspace = zeros(ComplexF32, ny, nro, nz)
    for p in raw.profiles
        columns = round.(Int, p.traj[1, :] .* nro .+ (nro + 1)/2)
        line = round(Int, p.traj[2, 1] * raw.params["reconSize"][2]) + ny÷2 + 1
        third = is3D ? round(Int, p.traj[3, 1] * nz) + nz÷2 + 1 : Int(p.head.idx.slice) + 1
        kspace[line, columns, third] = p.data[:, 1]
    end
    return kspace
end
