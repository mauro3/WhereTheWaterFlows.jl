# Misc post-processing functions

export catchment, catchment!, catchments, catchment_flux, prune_catchments, fill_dem
public find_source_area_exits

"""
    prune_catchments(catchments, minsize)

Sets all catchments which are smaller than minsize to `0`.
Catchments with number <1 are ignored.

Retained catchments receive consecutive positive labels.
Note that, as the catchments are re-numbered, the number will not correspond
to the sinks and pits anymore.

Counting and relabelling take O(ncells + maxlabel) time, with O(maxlabel)
auxiliary storage in addition to the output array.
"""
function prune_catchments(catchments, minsize)
    c = copy(catchments)
    n2 = max(0, maximum(catchments; init=0))
    counts = zeros(Int, n2)
    for label in catchments
        if label > 0
            counts[label] += 1
        end
    end
    colormap = zeros(Int, n2)
    nextcolor = 1
    for i=eachindex(counts)
        if counts[i] > 0 && counts[i] >= minsize
            colormap[i] = nextcolor
            nextcolor += 1
        end
    end

    for i=eachindex(c)
        if c[i]>0
            c[i] = colormap[c[i]]
        end
    end

    return c
end


"""
    catchment(dir, ij)

Calculates the catchment of one or several grid-point(s) ij.  If desired, the catchment
boundary can be calculated with `make_boundaries([c], [1])`.

Input
- dir -- direction field
- ij -- index of the point (2-Tuple, or CartesianIndex) or a Vector{CartesianIndex} for several

Returns
- catchment -- BitArray

Tip: only being off by one grid-point can make the difference
     between a tiny and a huge catchment!

See also: [`catchment!`](@ref), `catchments`.
"""
function catchment(dir, ij)
    out = similar(BitArray, axes(dir))
    catchment!(out, dir, ij)
    return out
end

"""
    catchment!(mask, dir, seeds) -> mask

Clear and fill a Boolean `mask` with the upstream catchment of `seeds`.

- Supply `mask` with the same axes as `dir`
- `seeds` a coordinate tuple, a `CartesianIndex`, or a collection of Cartesian indices.

Clears the mask once per call, but not between seeds; repeated seeds are ignored.

See also [`catchment`](@ref).
"""
catchment!(mask::AbstractMatrix{Bool}, dir, ij::Tuple{Integer,Integer}) =
    catchment!(mask, dir, CartesianIndex(ij...))
catchment!(mask::AbstractMatrix{Bool}, dir, ij::CartesianIndex) =
    catchment!(mask, dir, (ij,))
function catchment!(mask::AbstractMatrix{Bool}, dir, seeds)
    axes(mask) == axes(dir) || throw(DimensionMismatch("Mask and direction axes differ"))
    # Expose packed-bit storage without changing the output container.
    # https://github.com/rafaqz/DimensionalData.jl/issues/1244
    fill!(vec(mask), false)
    for ij in seeds
        _catchment!(mask, dir, ij)
    end
    return nothing
end
function _catchment!(c, dir, ij)
    c[ij] && return nothing
    c[ij] = true
    # proc upstream points
    for IJ in iterate_D9(ij, c)
        ij==IJ && continue
        c[IJ] && continue # this hits a point which is already processed,
                          # thus nothing more to do
        if flowsinto(IJ, dir[IJ], ij)
            _catchment!(c, dir, IJ)
        end
    end
    return nothing
end

"""
    catchment_flux(cellarea, c, color) = sum(cellarea[c.==color])
    catchment_flux(cellarea, c::Union{BitArray, Matrix{Bool}})

The total flux, i.e. input, in one catchment.
"""
catchment_flux(cellarea, c, color) = catchment_flux(cellarea, c.==color)
function catchment_flux(cellarea, c::Union{BitArray, AbstractMatrix{<:Bool}})
    size(cellarea) == size(c) || throw(DimensionMismatch("Flux and mask sizes differ"))
    total = zero(Base.promote_op(Base.add_sum, eltype(cellarea), eltype(cellarea)))
    for i in Base.LogicalIndex{Int}(vec(c))
      total += cellarea[i]
    end
    return total
end

"""
    find_source_area_exits(dir, sinks, labels, source; nlabels=maximum(labels))

Find where the flow paths exit the given source areas.

The source areas are given by `labels` (`1..nlabels`; `0` is no area). The source of each
labelled cell is routed downstream to the last cell of its area on its flow path, i.e. to
where the flow finally leaves that area. A path may leave an area and re-enter it; only
the final exit counts. The routing itself is not changed, and only cells draining to one
of the `sinks` are visited.

A flow path ends at the first of the `sinks` it reaches. Thus, as for [`catchment`](@ref),
`sinks` can also be any set of cells, e.g. those of a lake, and the result does not
depend on their order.

# Arguments
- `dir`: D8 flow directions.
- `sinks`: cells where the flow paths end (e.g. the `sinks` returned by
  [`waterflows`](@ref), plus any remaining pits, or lake cells); duplicates are ignored.
- `labels`: integer source-area labels, same size as `dir`.
- `source`: source per cell, same size as `dir`.
- `nlabels`: number of source areas; set it to keep areas absent from `labels` in
  `source_flux`.

# Returns
Named tuple with
- `cells`, `labels`, `flux`: the exit cells, their source area and the flux leaving there.
  An area can have several exits; exits with zero flux are included.
- `source_flux`: total source per area, equal to the sum of its exit fluxes.
- `visited_cells`: number of cells visited, e.g. to check that `sinks` cover the grid.

Note: the upstream walk is recursive, with depth up to the longest flow path. This may
cause a stack overflow on very big catchments.
"""
function find_source_area_exits(dir::AbstractMatrix, sinks,
                                labels::AbstractMatrix{<:Integer}, source::AbstractMatrix;
                                nlabels=maximum(labels))
    Base.require_one_based_indexing(dir, labels, source)
    axes(dir) == axes(labels) == axes(source) ||
        throw(DimensionMismatch("Directions, labels and source grids differ"))
    0 <= minimum(labels) && maximum(labels) <= nlabels ||
        throw(ArgumentError("Labels must lie between zero and nlabels"))
    T = float(eltype(source))
    is_sink = falses(size(dir))
    for I in sinks
        is_sink[I] = true
    end
    s = (;dir, labels, source, is_sink,
         exits=zeros(Int, nlabels), # per label: index into `cells` of the current exit
         cells=CartesianIndex{2}[], regions=Int[], flux=T[], source_flux=zeros(T, nlabels))
    visited = sum(I -> _find_source_area_exits!(s, I), unique(sinks); init=0)
    return (;cells=s.cells, labels=s.regions, flux=s.flux,
            source_flux=s.source_flux, visited_cells=visited)
end

function _find_source_area_exits!(s, I)
    # Walk upstream (depth first) from the sink. The first cell of a label met on the
    # way up is the last one on the way down: it becomes that label's exit for all
    # upstream cells, until the walk returns past it.
    label = s.labels[I]
    is_exit = label > 0 && s.exits[label] == 0
    if is_exit
        push!(s.cells, I)
        push!(s.regions, label)
        push!(s.flux, 0)
        s.exits[label] = length(s.cells)
    end
    if label > 0
        s.flux[s.exits[label]] += s.source[I]
        s.source_flux[label] += s.source[I]
    end
    visited = 1
    for J in iterate_D9(I, s.dir)
        # another sink ends the paths through it: it is walked from itself
        if J != I && !s.is_sink[J] && flowsinto(J, s.dir[J], I)
            visited += _find_source_area_exits!(s, J)
        end
    end
    is_exit && (s.exits[label] = 0) # sibling branches need their own exit
    return visited
end

"""
    catchments(dir, sinks::Union{Vector{Vector{CartesianIndex{2}}}, Vector{<:CartesianIndices{2}}}, dem=nothing;
                    check_sinks_overlap=true)

Make a map of catchments from different (non-overlapping) sinks.

See also: `catchment`
"""
function catchments(dir, sinks::Union{Vector{Vector{CartesianIndex{2}}}, Vector{<:CartesianIndices{2}}};
                    check_sinks_overlap=true)

    ncs = length(sinks)
    if check_sinks_overlap
        for s in sinks
            for loc in s
                for ss in sinks
                    ss===s && continue
                    loc in ss && error("Detected overlapping skinks.")
                end
            end
        end
    end
    @assert ncs<255 "More than 255 sinks not supported (yet)." # then use something else than UInt8
    out = fill!(similar(dir, UInt8), 0)
    for (i,s) in enumerate(sinks)
        c = catchment(dir, s)
        out .+= c*i
    end
    return out
end

"""
    fill_dem(dem, sinks, dir; small=0)

Fill the pits of a DEM (apply this after applying "drainpits",
which is done by default in `waterflows`). Returns the filled DEM.

Notes:
- this is *not* needed as pre-processing step to use the flow-routing
  function `waterflows`.
- routing on a filled DEM will not produce exactly the same flow pattern: on
  the shores of lakes streams which entered the lake can now go the other way.
  I suspect on most DEMs the differences will be very minimal.
- This uses a tree traversal to fill the DEM. It does it depth-first (as it
  is easier) which may lead to a stack overflow on a large DEM.
"""
function fill_dem(dem, sinks, dir; small=0)
    dem = copy(dem)
    Threads.@threads for sink in sinks
        _fill_ij!(-Inf, dem, sink, dir, small)
    end
    return dem
end

# The recursion goes up the catchment using `dir`.  If it ever encounters a point
# which has lower elevation than the previous one, it will set that point's elevation
# and all upstream points' elevation the elevation of the first point.
function _fill_ij!(ele, dem, ij, dir, small)
    if ele >= dem[ij]
        ele += 2*eps(ele)
        dem[ij] = ele
    else
        ele = dem[ij]
    end
    # proc upstream points
    for IJ in iterate_D9(ij, dem)
        ij==IJ && continue
        if flowsinto(IJ, dir[IJ], ij)
            _fill_ij!(ele, dem, IJ, dir, small)
        end
    end
    return nothing
end
