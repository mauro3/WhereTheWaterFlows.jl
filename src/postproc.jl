# Misc post-processing functions

export catchment, catchment!, catchments, catchment_flux, prune_catchments, fill_dem
public find_source_area_exits, outlet_labels, find_hinges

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
    axes(mask) != axes(dir) && throw(DimensionMismatch("Mask and direction axes differ"))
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
    size(cellarea) != size(c) && throw(DimensionMismatch("Flux and mask sizes differ"))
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

# Arguments
- `dir`: D8 flow directions.
- `sinks`: cells where the flow paths end (`dir` is `SINK` or `PIT`), e.g. the `sinks`
  returned by [`waterflows`](@ref) plus any remaining pits; duplicates are ignored.
  Other cells, e.g. of a lake, are rejected: changes in which lake drains into which
  would go unnoticed.
- `labels`: integer source-area labels, same size as `dir`.
- `source`: source per cell, same size as `dir`.
- `nlabels`: number of source areas; set it to keep areas absent from `labels` in
  `source_flux`.

# Returns
Named tuple with
- `cells`, `labels`, `flux`: the exit cells, their source area and the flux leaving there.
  An area typically has many exits; exits with zero flux are included.
- `source_flux`: total source per area, equal to the sum of its exit fluxes.
- `visited_cells`: number of cells visited, e.g. to check that `sinks` cover the grid.

Note: the upstream walk is recursive, with depth up to the longest flow path. This may
cause a stack overflow on very big catchments.
"""
function find_source_area_exits(dir::AbstractMatrix, sinks,
                                labels::AbstractMatrix{<:Integer}, source::AbstractMatrix;
                                nlabels=maximum(labels))
    Base.require_one_based_indexing(dir, labels, source)
    !(axes(dir) == axes(labels) == axes(source)) &&
        throw(DimensionMismatch("Directions, labels and source grids differ"))
    (minimum(labels) < 0 || maximum(labels) > nlabels) &&
        throw(ArgumentError("Labels must lie between zero and nlabels"))
    !all(I -> dir[I] in (SINK, PIT), sinks) &&
        throw(ArgumentError("All `sinks` must be sink or pit cells"))
    T = float(eltype(source))
    s = (;dir, labels, source,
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
        if J != I && flowsinto(J, s.dir[J], I)
            visited += _find_source_area_exits!(s, J)
        end
    end
    is_exit && (s.exits[label] = 0) # sibling branches need their own exit
    return visited
end

"""
    outlet_labels(c, sinks, outlets)

Label each cell with the number of the outlet it drains to.

# Arguments
- `c`, `sinks`: catchment colours and sinks as returned by [`waterflows`](@ref).
- `outlets`: groups of sink cells, e.g. grounding-line sections.

# Returns
- Matrix of outlet numbers (`UInt8` for up to 255 outlets, else `UInt16`); `0` for cells
  draining to a sink in no outlet, or to a pit.

Note that this is much faster than re-calculating them using `catchments`.
"""
function outlet_labels(c, sinks, outlets)
    T = length(outlets) <= typemax(UInt8) ? UInt8 : UInt16
    colour = Dict(I => k for (k, I) in enumerate(sinks)) # sink cell -> its colour in `c`
    outlet = zeros(T, length(sinks))                     # sink colour -> outlet number
    for (g, cells) in enumerate(outlets), I in cells
        k = get(colour, I, 0)
        k == 0 && throw(ArgumentError("Outlet cell $I is not a sink"))
        outlet[k] = g
    end
    return map(k -> 1 <= k <= length(sinks) ? outlet[k] : zero(T), c)
end

"""
    find_hinges(a, b, source; nout)

Find where water switches outlet between two routings `a` and `b`: the hinges.

Cells whose outlet differs between `a` and `b` form contested areas, one per ordered
outlet pair. In each routing, the source of each contested area is followed to where it
finally leaves the area (see [`find_source_area_exits`](@ref)). Unlabelled cells (`0`)
are never contested.

# Arguments
- `a`, `b`: the two routings, named tuples `(; dir, sinks, labels)` with the D8 directions,
  sinks and outlet labels (see [`outlet_labels`](@ref)).
- `source`: source per cell, the same for both routings.
- `nout`: number of outlets; defaults to the largest label.

# Returns
Named tuple with
- `cells`, `flux`: the exit cells and the flux leaving there.
- `from`, `to`: outlet in `a` and in `b` of the exit's contested area.
- `state`: the routing of the exit, `1` for `a` and `2` for `b`.
- `switched`: total source that changes outlet; the fluxes of each routing sum to it.
"""
function find_hinges(a, b, source; nout=Int(max(maximum(a.labels), maximum(b.labels))))
    # 1. contested areas: code u + (v-1)*nout of the ordered outlet pair (u, v), else 0
    T = nout^2 <= typemax(UInt16) ? UInt16 : Int
    contested(u, v) = u != v && u > 0 && v > 0
    codes = map((u, v) -> contested(u, v) ? T(u + (v - 1) * nout) : zero(T), a.labels, b.labels)
    switched = sum(source[i] for i in eachindex(codes) if codes[i] > 0; init=zero(float(eltype(source))))
    # 2. final exits of each contested area in both routings
    L = eltype(a.labels)
    out = (; cells=CartesianIndex{2}[], flux=typeof(switched)[], from=L[], to=L[], state=UInt8[])
    for (state, routing) in enumerate((a, b))
        r = find_source_area_exits(routing.dir, routing.sinks, codes, source; nlabels=nout^2)
        !isapprox(sum(r.flux), switched; rtol=1e-10, atol=1e-8) &&
            error("Contested source not fully routed to the sinks")
        append!(out.cells, r.cells); append!(out.flux, r.flux)
        append!(out.from, L.(mod1.(r.labels, nout))); append!(out.to, L.(cld.(r.labels, nout)))
        append!(out.state, fill(UInt8(state), length(r.cells)))
    end
    return (; out..., switched)
end

"""
    catchments(dir, groups) -> labels

Label each cell with the number of the group its water reaches first, following `dir`
downstream; `0` where it reaches none.

- `groups`: collections of cells, e.g. outlets (groups of sinks) or lakes. They must not
  share cells but may be nested: the cells upstream of a lake within an outlet's catchment
  get the lake's number.

Return a `UInt8` matrix; at most 255 groups.

Unlike the masks of [`catchment`](@ref), which include all upstream cells (so a lake's
catchment lies within its outlet's), the labels partition the domain. For outlets,
[`outlet_labels`](@ref) gives the same labels from the colours `c` of `waterflows`.
"""
function catchments(dir, groups)
    length(groups) > typemax(UInt8) && throw(ArgumentError("More than 255 groups"))
    labels = fill!(similar(dir, UInt8), 0)
    # label all group cells first, such that they end the upstream walks of other groups
    for (g, cells) in enumerate(groups), I in cells
        labels[I] ∉ (0, g) && throw(ArgumentError("Groups $(labels[I]) and $g share cell $I"))
        labels[I] = g
    end
    for cells in groups, I in cells
        _label_upstream!(labels, dir, I)
    end
    return labels
end
# Give the unlabelled cells upstream of `I` its label.
function _label_upstream!(labels, dir, I)
    for J in iterate_D9(I, dir)
        labels[J] == 0 && flowsinto(J, dir[J], I) &&
            (labels[J] = labels[I]; _label_upstream!(labels, dir, J))
    end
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
