module Randomly

using ..WhereTheWaterFlows
const WWF = WhereTheWaterFlows
using ..Subglacially

using ProgressMeter
using Random
using Serialization

include("grf.jl")
include("blocksparse.jl")

export Uncertainty, map_mc, combine!, make_fns_subaerial, make_fns_subglacial,
       gaussian_kernel, exponential_kernel
public field_rng

"""
Type to hold the uncertainty information for a field.

- absuc=0 -- absolute uncertainty as std (array or scalar)
- reluc=0 -- relative (to local field value) uncertainty as std (array or scalar)
- correlation_length=1 -- ditto (scalar)
- abs_bounds=(-Inf,Inf) -- values of the GRF are constrained to lie within these bounds (simple crop,
                            after being scaled with absuc and reluc)

When both uncertainties are zero (including all-zero arrays), sampling skips
GRF setup and FFTs and consumes no random draws. Perturbation bounds still apply.
"""
struct Uncertainty{A,R,C}
    absuc::A
    reluc::R
    correlation_length::Float64
    covariance_fn::C
    abs_bounds::Tuple{Float64,Float64}
end

function Uncertainty(; absuc=0,
                       reluc=0,
                       correlation_length=1,
                       covariance_fn=gaussian_kernel,
                       abs_bounds=(-Inf, Inf))
    return Uncertainty(absuc, reluc, Float64(correlation_length),
                       covariance_fn, Float64.(abs_bounds))
end

"""
    field_rng(seed, name) -> Xoshiro

Make the RNG for field `name` of the draw with `seed`.

It depends only on `seed` and `name`, not on which other fields are sampled or in
which order. Thus the field `name` of a draw stays the same when other uncertain
fields are added or removed. Use it in custom samplers to get the same property.
"""
field_rng(seed::Integer, name::Symbol) = Xoshiro([UInt64(seed); codeunits(String(name))])

function make_sampler(dx, field, uncert)
    if iszero(uncert.absuc) && iszero(uncert.reluc)
        # Keep the usual scaling/bounds path, but avoid kernel setup and FFTs.
        # The unused argument would be the random RNG argument.
        return _ -> fill!(similar(field), zero(eltype(field)))
    end
    (;correlation_length, covariance_fn) = uncert
    len = correlation_length/dx
    nx, ny = size(field)
    T = eltype(field)

    return make_grf_sampler(nx, ny, covariance_fn, len; T, fftw_plan=nothing)
end

"""
    make_field_realization(rng, field, sampler, uncert::Uncertainty)

Make a realization of a field, drawing the random numbers from `rng`.
"""
function make_field_realization(rng::AbstractRNG, field, sampler, uncert::Uncertainty)
    (;absuc, reluc, abs_bounds) = uncert
    s = sampler(rng)

    # scale amplitude with the error
    @. s = s*absuc + field*s*reluc

    if abs_bounds!=(-Inf, Inf)
        s .= clamp.(s, abs_bounds...)
    end

    # add to field
    return field .+ s
end

"""
    map_mc(model, sample, initialize, aggregate!, n;
           progressmeter=true, seed=nothing, aggr=nothing, checkpoint=nothing, checkpoint_every=20)

Run Monte Carlo sampling and aggregate model outputs in place; can continue a run.

Args
- model   -- the model function, runs with `output = model(sample(seed)...)`
- sample  -- `input = sample(seed)` returns the sample for the `UInt64` `seed`, to use
             as input to model. The same seed must give the same sample.
- initialize -- called once to create aggregation storage (no arguments); must return
                a named tuple `aggr = initialize()`
- aggregate! -- called as `aggregate!(aggr, model(sample(seed)...))` for each of the `n` realizations

Kwargs
- `progressmeter=true` -- set `false` to suppress progress updates
- `seed=nothing` -- the run's seed, from whose stream the per-draw seeds are taken;
  `nothing` picks one at random. Draw `k` gets the same seed whatever `n` is.
- checkpointing:
  - `checkpoint=nothing` -- file to save the aggregate to (`deserialize(file)` reads it);
    `nothing` saves nothing
  - `checkpoint_every=20` -- save every that many draws and after the last one; at most
    that many draws are lost on a crash or Ctrl-C. Keep it even with hinges, so that
    checkpoints hold whole pairs and can be combined.
- resuming, from either:
  - `checkpoint=file` -- if `file` exists, continue the aggregate in it
  - `aggr=nothing` -- an aggregate to continue in place (not with an existing `file`)

The run continues with its seed up to `n` draws; a larger `n` runs more draws. It
errors if the aggregate holds more than `n` draws, has another `seed`, combines
several runs or is finalized.

Return the aggregate, extended with `sample_seeds`, the seed of each draw in
accumulation order, and `runs = [(; seed, n)]`, the run's seed and number of draws (one
entry per run once combined).

Draw `k` can be replayed with `model(sample(aggr.sample_seeds[k])...)`.

The aggregate is not finalized: merge runs with [`combine!`](@ref), then call `finalize!(aggr)` once
when done.

The sample count must be at most 2048 because catchment frequencies use Float16
counts.
"""
function map_mc(model, sample, initialize, aggregate!, n;
                progressmeter=true, seed=nothing, aggr=nothing, checkpoint=nothing, checkpoint_every=20)
    n>2048 && error("""Cannot take more than 2048 samples as otherwise
                       the aggregation for the catchment probabilities does not work anymore
                       as Float16 are used.""")
    # initialize aggregate storage, or continue `aggr` or the checkpoint
    if !isnothing(checkpoint) && isfile(checkpoint)
        !isnothing(aggr) && throw(ArgumentError("Pass `aggr` or an existing checkpoint, not both"))
        aggr = deserialize(checkpoint)
    end
    aggr = if !isnothing(aggr)
        a = aggr
        length(a.runs) != 1 && throw(ArgumentError(
            "The aggregate combines several runs; continue those instead"))
        haskey(a, :finalized) && a.finalized[] && throw(ArgumentError(
            "Cannot continue a finalized aggregate"))
        !isnothing(seed) && seed != only(a.runs).seed && throw(ArgumentError(
            "The aggregate has seed $(only(a.runs).seed), not $seed"))
        only(a.runs).n > n && throw(ArgumentError(
            "The aggregate holds more than $n draws"))
        a
    else
        a = initialize()
        (!(a isa NamedTuple) || haskey(a, :sample_seeds) || haskey(a, :runs)) && throw(ArgumentError(
            "`initialize()` must return a named tuple without `sample_seeds` or `runs` fields"))
        merge(a, (;sample_seeds=UInt64[], runs=[(; seed=UInt64(isnothing(seed) ? rand(UInt64) : seed), n=0)]))
    end
    # draw all seeds up front, such that sampling cannot shift the seed stream
    run_seed, done = only(aggr.runs)
    seeds = rand(Xoshiro(run_seed), UInt64, n)
    aggr.sample_seeds != seeds[1:done] && error(
        "The aggregate's draws differ from its seed's stream (other Julia version?)")
    p = Progress(n; enabled=progressmeter)
    update!(p, done)
    for i=done+1:n
        aggregate!(aggr, model(sample(seeds[i])...))
        push!(aggr.sample_seeds, seeds[i])
        aggr.runs[1] = (; seed=run_seed, n=i)
        next!(p)
        !isnothing(checkpoint) && (i % checkpoint_every == 0 || i == n) &&
            _save_checkpoint(checkpoint, aggr)
    end
    return aggr
end

# Write to a temporary file first, such that an interrupt never leaves a broken checkpoint.
function _save_checkpoint(path, aggr)
    serialize(path * ".tmp", aggr)
    mv(path * ".tmp", path; force=true)
end

"""
    combine!(a, b) -> a

Add the unfinalized Monte Carlo aggregate `b` to `a`, e.g. to merge two runs or halves.

Follows the convention of the built-in aggregates: arrays with two or more dimensions
and numeric `Ref`s are sums and are added; vectors are per-draw records and are appended
(vectors of vectors element-wise); named tuples are combined field by field. Other
fields, e.g. an unpaired hinge draw, must be `nothing` in both.

The runs must have distinct seeds. With hinges, each run must have an even number of
draws.
"""
function combine!(a::NamedTuple, b::NamedTuple)
    keys(a) != keys(b) && throw(ArgumentError("Aggregates have different fields"))
    haskey(a, :finalized) && (a.finalized[] || b.finalized[]) &&
        throw(ArgumentError("Cannot combine finalized aggregates"))
    haskey(a, :sample_seeds) && !isdisjoint(a.sample_seeds, b.sample_seeds) &&
        throw(ArgumentError("Aggregates share draws (same seeds)"))
    haskey(a, :n_samples) && haskey(a, :catchments) && a.n_samples[] + b.n_samples[] > 2048 &&
        error("Cannot combine to more than 2048 samples (Float16 catchment counts)")
    for k in keys(a)
        k != :finalized && _combine!(a[k], b[k])
    end
    return a
end
_combine!(a::NamedTuple, b::NamedTuple) = (foreach(_combine!, a, b); a)
_combine!(a::Base.RefValue{<:Number}, b::Base.RefValue{<:Number}) = (a[] += b[]; a)
_combine!(a::Base.RefValue, b::Base.RefValue) = isnothing(a[]) && isnothing(b[]) ? a :
    throw(ArgumentError("Cannot combine aggregates with an unpaired hinge draw"))
_combine!(a::AbstractVector, b::AbstractVector) = append!(a, b)
_combine!(a::AbstractVector{<:AbstractVector}, b::AbstractVector{<:AbstractVector}) =
    (foreach(append!, a, b); a)
_combine!(a::AbstractArray, b::AbstractArray) = _add!(a, b)

# Hinges (see `find_hinges`) between the disjoint draw pairs (1,2), (3,4), ... of a run,
# with the prescribed (baseline) source; the first draw of a pair waits in `hinge_pending`.
_init_hinges(sz) = (;hinge=zeros(Float32, sz), hinge_pairs=NamedTuple[], hinge_pending=Ref{Any}(nothing))
function _aggregate_hinges!(aggr, routing, outlets, source)
    labels = WWF.outlet_labels(routing.c, routing.sinks, outlets)
    current = (;routing.dir, routing.sinks, labels)
    pending = aggr.hinge_pending[]
    isnothing(pending) && return (aggr.hinge_pending[] = current; aggr)
    h = WWF.find_hinges(pending, current, source; nout=length(outlets))
    for (I, q) in zip(h.cells, h.flux)
        aggr.hinge[I] += q
    end
    push!(aggr.hinge_pairs, h)
    aggr.hinge_pending[] = nothing
    return aggr
end
# mean exit flux per cell and draw
_finalize_hinges!(aggr) = (np = length(aggr.hinge_pairs); np > 0 && (aggr.hinge ./= 2np); aggr)

# Mark the aggregate as finalized; finalizing twice would divide twice.
function _set_finalized!(aggr)
    aggr.finalized[] && throw(ArgumentError("Aggregate is already finalized"))
    aggr.finalized[] = true
end

"""
    make_fns_subglacial(dx,
                          surfdem, surfdem_uc,
                          beddem, beddem_uc,
                          floatfrac, floatfrac_uc,
                          source, source_uc,
                          ctch_sinks;
                          mask::AbstractMatrix=fill!(similar(surfdem, Bool), true),
                          gamma=0.0,
                          min_lake_depth=10.0, # default min lake depth under which value are not aggregated
                          rhow=RHOW, rhoi=RHOI,
                          catchment_storage=:blocksparse,
                          catchment_blocksize=_CATCHMENT_BLOCKSIZE,
                          hinges=false)

Build a named tuple of callbacks for stochastic subglacial routing with `map_mc`.

Args
- `dx` -- grid spacing
- `surfdem, beddem, floatfrac, source` -- baseline fields used for sampling and routing
- `floatfrac` must be an array with the same size as `surfdem`.
  A scalar is not accepted here; use `fill(value, size(surfdem)...)` for a
  spatially uniform flotation field.
- `surfdem_uc, beddem_uc, floatfrac_uc, source_uc` -- corresponding `Uncertainty` objects
- `ctch_sinks` -- sink groups used for catchment masks/flux aggregation

Kwargs
- `mask` -- routing mask passed to `Subglacially.waterflows_subglacial`
- `gamma` -- pressure-melting deflection parameter; defaults to `0.0` when omitted. Otherwise
             set to WWF.GAMMA for a standard value.
- `min_lake_depth` -- strict depth threshold for lake occurrence and volume; volumes
  sum full qualifying depths times `dx^2`, not excess depths above the threshold
- `rhow`, `rhoi` -- water and ice density overrides
- `catchment_storage` -- `:blocksparse` (default) for lazy-zero tiled storage,
  or `:dense` for a conventional Float16 array. Both retain `(x, y, group)` indexing.
  Counts and final probabilities use the same storage; other outputs are unchanged.
- `catchment_blocksize` -- square tile size for `:blocksparse` storage; defaults to
  50. It changes memory use and update performance, not results, and is ignored for
  `:dense` storage.
- `hinges=false` -- also compute the hinges (see `WWF.find_hinges`) between
  the draw pairs (1,2), (3,4), ..., with `ctch_sinks` as outlets (they must consist of
  sink cells) and the baseline `source` times `dx^2`. Adds `hinge` (exit flux per cell,
  summed; after `finalize!` the mean per draw) and `hinge_pairs` (one `find_hinges`
  result per pair).

Return `(; model, sample, initialize, aggregate!, finalize!)`:
- `model(surf, bed, floatfrac, source)` returns
  `(;surf, bed, dx, floatfrac, source), waterflows_subglacial(...)`.
- `sample([seed])` returns `surf, bed, float, source`; each field's noise comes from
  [`field_rng`](@ref)`(seed, name)` with `name` one of `:surface, :bed, :floatfrac, :source`.
  `seed` defaults to `rand(UInt64)`.
- `initialize()` creates fresh aggregate storage.
- `aggregate!(aggr, out)` accumulates one model output in place.
- `finalize!(aggr)` normalizes accumulated maps, leaving per-sample vectors unchanged.
  Call it once, when done; it sets `aggr.finalized[]`.
"""
function make_fns_subglacial(dx,
                              surfdem::AbstractMatrix, surfdem_uc,
                              beddem::AbstractMatrix, beddem_uc,
                              floatfrac::AbstractMatrix, floatfrac_uc,
                              source::AbstractMatrix, source_uc,
                              ctch_sinks;
                              mask::AbstractMatrix=fill!(similar(surfdem, Bool), true),
                              gamma=0.0,
                              min_lake_depth=10.0, # default min lake depth under which value are not aggregated
                              rhow=Subglacially.RHOW, rhoi=Subglacially.RHOI,
                              catchment_storage=:blocksparse,
                              catchment_blocksize=_CATCHMENT_BLOCKSIZE,
                              hinges=false)

    size(floatfrac) != size(surfdem) && throw(DimensionMismatch("floatfrac must have the same size as surfdem"))

    model(surf, bed, floatfrac, source) = ((;surf, bed, dx, floatfrac, source),
                                             Subglacially.waterflows_subglacial(surf, bed, dx, floatfrac, source, mask;
                                                                                gamma, drain_pits=true,
                                                                                bnd_as_sink=true,
                                                                                nan_as_sink=true,
                                                                                rhow, rhoi, ctch_sinks))
    # pre-compute the GRF samplers
    surfdem_grf_sampler = make_sampler(dx, surfdem, surfdem_uc)
    beddem_grf_sampler = make_sampler(dx, beddem, beddem_uc)
    floatfrac_grf_sampler = make_sampler(dx, floatfrac, floatfrac_uc)
    source_grf_sampler = make_sampler(dx, source, source_uc)
    function sample(seed=rand(UInt64))
        surf = make_field_realization(field_rng(seed, :surface), surfdem, surfdem_grf_sampler, surfdem_uc)
        bed = make_field_realization(field_rng(seed, :bed), beddem, beddem_grf_sampler, beddem_uc)
        float = make_field_realization(field_rng(seed, :floatfrac), floatfrac, floatfrac_grf_sampler, floatfrac_uc)
        src = make_field_realization(field_rng(seed, :source), source, source_grf_sampler, source_uc)
        return surf, bed, float, src
    end

    # initialize storage
    function initialize()
        # TODO maybe use Float16 (but that only goes to 65000!)
        sz = size(surfdem)
        (;areas_total = zeros(Float32,sz),
          areas_extra = zeros(Float32,sz),
          melt_rate = zeros(Float32,sz),
          lake_depth_fixed_surface = zeros(Float32,sz),
          lake_mask_fixed_surface = zeros(Float32,sz),
          lake_depth_free_surface = zeros(Float32,sz),
          lake_mask_free_surface = zeros(Float32,sz),
          sc_locs = zeros(Float32,sz),
          kappas = zeros(Float32,sz),
          catchments = _init_catchments(sz, length(ctch_sinks), catchment_storage;
                                        blocksize=catchment_blocksize),
          catchment_fluxes = (total=[Float32[] for s in ctch_sinks],
                              dissipation=[Float32[] for s in ctch_sinks],
                              pressmelt=[Float32[] for s in ctch_sinks]),
          n_samples = Ref(0),
          lake_vol_fixed_surface = Float32[],
          lake_vol_free_surface = Float32[],
          finalized = Ref(false),
          (hinges ? _init_hinges(sz) : (;))...)
    end

    # aggregate values
    hinge_source = hinges ? source .* dx^2 : nothing
    function aggregate!(aggr, res)
        # unpack
        input, output = res
        (;area) = output.routing
        (;sc_locs, kappas) = output.pressmelt
        (;depth_fixed_surface, depth_free_surface) = output.lakes
        (;masks, fluxes) = output.sink_catchments

        aggr.areas_total .+= area.total
        aggr.areas_extra .+= area.extra
        aggr.melt_rate .+= area.dissipation_melt_rate .+ area.pressure_melt_rate
        aggr.lake_depth_fixed_surface .+= depth_fixed_surface
        aggr.lake_mask_fixed_surface .+= depth_fixed_surface.>min_lake_depth

        aggr.lake_depth_free_surface .+= depth_free_surface
        aggr.lake_mask_free_surface .+= depth_free_surface.>min_lake_depth

        push!(aggr.lake_vol_fixed_surface,
              sum(Float32.(depth_fixed_surface[depth_fixed_surface .> min_lake_depth])) * dx^2)
        push!(aggr.lake_vol_free_surface,
              sum(Float32.(depth_free_surface[depth_free_surface .> min_lake_depth])) * dx^2)

        aggr.sc_locs .+= sc_locs
        aggr.kappas .+= kappas

        for i=1:length(fluxes.total)
            push!(aggr.catchment_fluxes.total[i], fluxes.total[i])
            push!(aggr.catchment_fluxes.dissipation[i], fluxes.dissipation[i])
            push!(aggr.catchment_fluxes.pressmelt[i], fluxes.pressmelt[i])
            _accumulate_catchment!(aggr.catchments, masks[i], i)
        end
        hinges && _aggregate_hinges!(aggr, output.routing, ctch_sinks, hinge_source)

        aggr.n_samples[] += 1
        return aggr
    end

    # Finalize by taking the mean (except for the catchment_fluxes, which are separate records
    # for each forward model run)
    function finalize!(aggr)
        _set_finalized!(aggr)
        n = aggr.n_samples[]
        aggr.areas_total ./= n
        aggr.areas_extra ./= n
        aggr.melt_rate ./= n
        aggr.lake_depth_fixed_surface ./= n
        aggr.lake_mask_fixed_surface ./= n

        aggr.lake_depth_free_surface ./= n
        aggr.lake_mask_free_surface ./= n

        aggr.sc_locs ./= n
        aggr.kappas ./= n

        _normalize_catchments!(aggr.catchments, n)
        hinges && _finalize_hinges!(aggr)

        return aggr
    end

    return (; model, sample, initialize, aggregate!, finalize!)
end

"""
    make_fns_subaerial(dx,
                        dem, dem_uc,
                        source, source_uc,
                        ctch_sinks;
                        drain_pits=true,
                        bnd_as_sink=true,
                        nan_as_sink=true,
                        catchment_storage=:blocksparse,
                        catchment_blocksize=_CATCHMENT_BLOCKSIZE,
                        hinges=false)

Build a named tuple of callbacks for stochastic subaerial routing with `map_mc`.

Args
- `dx` -- grid spacing
- `dem, source` -- baseline elevation and source fields
- `dem_uc, source_uc` -- corresponding `Uncertainty` objects
- `ctch_sinks` -- sink groups used for catchment masks/flux aggregation

Kwargs
- `drain_pits`, `bnd_as_sink`, `nan_as_sink` -- forwarded to `WWF.waterflows`
- `catchment_storage` -- `:blocksparse` (default) for lazy-zero tiled storage,
  or `:dense` for a conventional Float16 array. Both retain `(x, y, group)` indexing.
  Counts and final probabilities use the same storage; other outputs are unchanged.
- `catchment_blocksize` -- square tile size for `:blocksparse` storage; defaults to
  50. It changes memory use and update performance, not results, and is ignored for
  `:dense` storage.
- `hinges=false` -- also compute the hinges (see `WWF.find_hinges`) between
  the draw pairs (1,2), (3,4), ..., with `ctch_sinks` as outlets (they must consist of
  sink cells) and the baseline `source` times `dx^2`. Adds `hinge` (exit flux per cell,
  summed; after `finalize!` the mean per draw) and `hinge_pairs` (one `find_hinges`
  result per pair).

Return `(; model, sample, initialize, aggregate!, finalize!)`:
- `model(dem_, source_)` returns `(; dem, dx, source), waterflows(...)`.
- `sample([seed])` returns one sampled `(dem_, source_)`; each field's noise comes from
  [`field_rng`](@ref)`(seed, name)` with `name` one of `:dem, :source`.
  `seed` defaults to `rand(UInt64)`.
- `initialize()` creates fresh aggregate storage.
- `aggregate!(aggr, out)` accumulates one model output in place.
- `finalize!(aggr)` normalizes accumulated maps, leaving per-sample vectors unchanged.
  Call it once, when done; it sets `aggr.finalized[]`.
"""
function make_fns_subaerial(dx,
                            dem, dem_uc,
                            source, source_uc,
                            ctch_sinks;
                            drain_pits=true,
                            bnd_as_sink=true,
                            nan_as_sink=true,
                            catchment_storage=:blocksparse,
                            catchment_blocksize=_CATCHMENT_BLOCKSIZE,
                            hinges=false)

    model(dem_, source_) = ((;dem=dem_, dx, source=source_),
                            WWF.waterflows(dem_, source_ .* dx^2;
                                                          drain_pits, bnd_as_sink, nan_as_sink))

    # pre-compute the GRF samplers
    dem_sampler = make_sampler(dx, dem, dem_uc)
    source_sampler = make_sampler(dx, source, source_uc)
    function sample(seed=rand(UInt64))
        dem_ = make_field_realization(field_rng(seed, :dem), dem, dem_sampler, dem_uc)
        src_ = make_field_realization(field_rng(seed, :source), source, source_sampler, source_uc)
        return dem_, src_
    end

    # initialize storage
    function initialize()
        sz = size(dem)
        return (;areas_total = zeros(Float32, sz),
                stream_length = zeros(Float32, sz),
                catchments = _init_catchments(sz, length(ctch_sinks), catchment_storage;
                                              blocksize=catchment_blocksize),
                catchment_fluxes = [Float32[] for _ in ctch_sinks],
                n_samples = Ref(0),
                finalized = Ref(false),
                (hinges ? _init_hinges(sz) : (;))...)
    end
    hinge_source = hinges ? source .* dx^2 : nothing

    # aggregate values
    catchment_mask = similar(BitArray, axes(dem)) # scratch storage to avoid allocations
    function aggregate!(aggr, res)
        (input, output) = res
        aggr.areas_total .+= output.area
        aggr.stream_length .+= output.slen

        for i=1:length(ctch_sinks)
            WWF.catchment!(catchment_mask, output.dir, ctch_sinks[i])
            _accumulate_catchment!(aggr.catchments, catchment_mask, i)
            flux = WWF.catchment_flux(input.source, catchment_mask) * input.dx^2
            push!(aggr.catchment_fluxes[i], flux)
        end
        hinges && _aggregate_hinges!(aggr, output, ctch_sinks, hinge_source)

        aggr.n_samples[] += 1
        return aggr
    end

    # finalize output
    function finalize!(aggr)
        _set_finalized!(aggr)
        n = aggr.n_samples[]
        aggr.areas_total ./= n
        aggr.stream_length ./= n
        _normalize_catchments!(aggr.catchments, n)
        hinges && _finalize_hinges!(aggr)
        return aggr
    end

    return (; model, sample, initialize, aggregate!, finalize!)
end

end
