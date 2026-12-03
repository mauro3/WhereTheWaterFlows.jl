# [WhereTheWaterFlows.Randomly (WWFR)](@id RandomlyGuide)

`WWFR` provides Monte Carlo wrappers to propagate field
uncertainty through deterministic routing models.

It supports subaerial routing uncertainty (`make_fns_subaerial`),
subglacial routing uncertainty (`make_fns_subglacial`). It implements the spatial
uncertainty in the input fields using configurable Gaussian random fields (GRFs)
which produce spatially correlated noise.

## Minimal subaerial-routing example

```@example randomly
using WhereTheWaterFlows, CairoMakie
using Statistics
using Random; Random.seed!(42)

WWFR = WhereTheWaterFlows.Randomly

n = 80
dx = 100.0
x = range(-pi, pi, length=n)
dem = sin.(x) .* cos.(x')
source = fill(1e-3 / dx^2, size(dem))

# specify uncertainty on input fields:
dem_uc = WWFR.Uncertainty()  # fixed DEM
source_uc = WWFR.Uncertainty(absuc=0.0, reluc=0.2, correlation_length=15 * dx) # uncertain source

# Catchment defined by sink-cells which is tracked in the MC run
ctch_sinks = [CartesianIndices((1:n, 1:1))[:]]

# Setup MC-run
(; model, sample, initialize, aggregate!, finalize!) = WWFR.make_fns_subaerial(dx,
                                                 dem, dem_uc,
                                                 source, source_uc,
                                                 ctch_sinks)

# run MC
aggr = WWFR.map_mc(model, sample, initialize, aggregate!, 100; progressmeter=false)
finalize!(aggr)

# make a histogram of discharge in the catchment specified above
mu, sd = mean(aggr.catchment_fluxes[1]), std(aggr.catchment_fluxes[1])
hist(aggr.catchment_fluxes[1],
     axis=(title  = "mean = $(round(mu, sigdigits=4)), std = $(round(sd, sigdigits=4))",
     xlabel = "flux", ylabel="freq."))
```

## Workflow

Typical usage is:

1. define uncertainty models for uncertain fields,
2. build `model`, `sample`, `initialize`, `aggregate!`, and `finalize!` with `make_fns_*`,
3. run Monte Carlo with `map_mc`, possibly in several runs merged with `combine!`
   (see [Long runs](@ref LongRuns)),
4. call `finalize!(aggr)` once, when done.

The key design idea is that `map_mc` is generic: it does not know anything
about routing fields. It calls four functions you provide; the fifth, `finalize!`,
you call yourself:

- `sample(seed)`: generate the stochastic input realization for `seed`,
- `model(args...)`: run one deterministic forward model,
- `initialize()`: create fresh aggregate storage,
- `aggregate!(aggr, output)`: accumulate one realization in place,
- `finalize!(aggr)`: normalize aggregate storage in place.

Both wrappers return the named tuple `(; model, sample, initialize, aggregate!, finalize!)`.
Use named destructuring to select the callbacks needed by your workflow.

## Output interpretation

### Subareal aggregate outputs (`make_fns_subaerial`)
For subaerial runs, aggregated outputs:

- `areas_total`: Monte Carlo mean routed area/discharge field
- `stream_length`: Monte Carlo mean stream-length field
- `catchments`: per-sink occurrence frequency map (0-1)
- `catchment_fluxes`: per-sink vectors of sample fluxes
- `sample_seeds`: seed of each draw, see [Seeded sampling and replay](@ref SeededSampling)
- `finalized[]`: whether `finalize!` was called
- `hinge`, `hinge_pairs` (with `hinges=true`): as for the subglacial wrapper below

### [Subglacial aggregate outputs (`make_fns_subglacial`)](@id SubglAggr)

The table below consolidates all fields produced by `aggr = map_mc(...)` when
using `make_fns_subglacial`.

| Field | Shape / type | Meaning | Reduction semantics |
|---|---|---|---|
| `aggr.areas_total` | `Matrix{Float32}` | Total routed discharge proxy [m^3/s] | Mean over samples |
| `aggr.areas_extra` | `Matrix{Float32}` | Extra routed discharge from subglacial melt terms [m^3/s] | Mean over samples |
| `aggr.melt_rate` | `Matrix{Float32}` | Dissipation + pressure-melt generation rate [m/s] | Mean over samples |
| `aggr.lake_depth_fixed_surface` | `Matrix{Float32}` | Lake depth for fixed-surface assumption [m] | Mean over samples |
| `aggr.lake_mask_fixed_surface` | `Matrix{Float32}` | Lake-occurrence frequency (depth `> min_lake_depth`) for fixed-surface case [0, 1] | Fraction over samples |
| `aggr.lake_depth_free_surface` | `Matrix{Float32}` | Lake depth for free-surface assumption [m] | Mean over samples |
| `aggr.lake_mask_free_surface` | `Matrix{Float32}` | Lake-occurrence frequency (depth `> min_lake_depth`) for free-surface case [0, 1] | Fraction over samples |
| `aggr.sc_locs` | `Matrix{Float32}` | Supercooling occurrence frequency [0, 1] | Fraction over samples |
| `aggr.kappas` | `Matrix{Float32}` | Mean supercooling deflection | Mean over samples |
| `aggr.catchments` | `BlockArray{Float16,3}` by default (`nx x ny x n_groups`, `catchment_blocksize`-sized tiles); `Array{Float16,3}` with `catchment_storage=:dense` | Catchment-membership frequency for each `ctch_sinks` group [0, 1] | Fraction over samples |
| `aggr.catchment_fluxes.total` | `Vector{Vector{Float32}}` (length `n_groups`) | Per-group total outlet flux [m^3/s] | Per-sample vectors (not averaged) |
| `aggr.catchment_fluxes.dissipation` | `Vector{Vector{Float32}}` (length `n_groups`) | Per-group dissipation-melt flux contribution records [m^3/s] | Per-sample vectors (not averaged) |
| `aggr.catchment_fluxes.pressmelt` | `Vector{Vector{Float32}}` (length `n_groups`) | Per-group pressure-melt flux contribution records [m^3/s] | Per-sample vectors (not averaged) |
| `aggr.lake_vol_fixed_surface` | `Vector{Float32}` (length `n_samples`) | Lake volume [m^3]: `dx^2` times the sum of full depths `> min_lake_depth` (fixed-surface case) | Per-sample vector (not averaged) |
| `aggr.lake_vol_free_surface` | `Vector{Float32}` (length `n_samples`) | Lake volume [m^3]: `dx^2` times the sum of full depths `> min_lake_depth` (free-surface case) | Per-sample vector (not averaged) |
| `aggr.n_samples[]` | `Int` (`Ref`) | Number of Monte Carlo realizations accumulated | Final count |
| `aggr.sample_seeds` | `Vector{UInt64}` (length `n_samples`) | Seed of each draw, see [Seeded sampling and replay](@ref SeededSampling) | Per-sample vector (added by `map_mc`) |
| `aggr.finalized[]` | `Bool` (`Ref`) | Whether `finalize!` was called | Set by `finalize!` |
| `aggr.hinge` | `Matrix{Float32}` (`hinges=true` only) | Flux leaving contested areas per cell [m^3/s] | Mean over the draws of all pairs |
| `aggr.hinge_pairs` | `Vector` of [`find_hinges`](@ref WhereTheWaterFlows.find_hinges) results (`hinges=true` only) | Hinge exits of each draw pair | Per-pair vector (not averaged) |

Notes:

- For `aggr.catchment_fluxes.*`, element `i` is the flux distribution for outlet
  group `i`; each inner vector has length `aggr.n_samples`.
- If `ctch_sinks` is empty, `aggr.catchments` has zero groups and
  `aggr.catchment_fluxes.*` are empty vectors.

## Uncertainty model

`Uncertainty` stores how one field should be perturbed:

```julia
Uncertainty(; absuc=0,
              reluc=0,
              correlation_length=1,
              covariance_fn=gaussian_kernel,
              abs_bounds=(-Inf, Inf))
```

For a base field `f`, each realization is generated as:

1. draw a zero-mean unit-variance correlated GRF `xi`,
2. scale it with absolute and relative amplitudes,
3. optionally clip perturbation values,
4. add perturbation back to the field.

In code terms (as implemented):

```julia
delta = xi .* absuc .+ xi .* f .* reluc
delta = clamp.(delta, abs_bounds...)
f_realization = f .+ delta
```

### Parameter meaning

| Field | Meaning |
|---|---|
| `absuc` | Absolute perturbation amplitude (scalar or array-like) |
| `reluc` | Relative perturbation amplitude, scaled by local field value |
| `correlation_length` | Correlation length in physical units (same units as `dx`) |
| `covariance_fn` | Spatial kernel (`gaussian_kernel`, `exponential_kernel`, or custom) |
| `abs_bounds` | Bounds applied to perturbation `delta` before adding to field |

## GRFs: how they work

WWFR uses FFT-based GRF sampling (following Raess et al., 2019).

Correlation length conversion: if the grid spacing is `dx`, then WWFR converts:
```julia
len = correlation_length / dx
```
so kernels operate in cell units.

Kernel choice:
- `gaussian_kernel`: smoother, more diffuse perturbations
- `exponential_kernel`: rougher, shorter-scale structure for same nominal length
- custom kernel: pass any `kernel_fn(nx, ny, len)` compatible function

## What can be configured

High-level Monte Carlo controls:
- `map_mc(model, sample, initialize, aggregate!, n;
  progressmeter=true, seed=nothing, aggr=nothing, checkpoint=nothing, checkpoint_every=20)`
- `n`: number of realizations (`n <= 2048` enforced)
- `progressmeter`: set `false` for quiet batch/CI runs
- `seed`: the run's seed, seeding the stream of per-draw seeds (default: picked with
  Julia's global RNG); stored with the number of draws in `aggr.runs`
- `checkpoint`, `checkpoint_every`: save the aggregate to a file every so many draws,
  and continue from it

Subaerial wrapper (`make_fns_subaerial`):
- uncertain fields: `dem`, `source`
- routing controls: `drain_pits`, `bnd_as_sink`, `nan_as_sink`
- sink groups for aggregation: `ctch_sinks`
- hinges between draw pairs: `hinges=true` (see [Long runs](@ref LongRuns))
- catchment storage: `catchment_storage=:blocksparse` (default), or `:dense`
- catchment tile size: `catchment_blocksize=50` (square tiles, `:blocksparse` only)

Subglacial wrapper (`make_fns_subglacial`):
- uncertain fields: `surfdem`, `beddem`, `floatfrac`, `source`
  - Note: unlike `waterflows_subglacial`, which accepts scalar `floatfrac`,
    `make_fns_subglacial` requires `floatfrac` to be an array.
- physical controls: `gamma`, `rhow`, `rhoi`
- processing controls: `mask`, `ctch_sinks`, `min_lake_depth`
- hinges between draw pairs: `hinges=true` (see [Long runs](@ref LongRuns))
- catchment storage: `catchment_storage=:blocksparse` (default), or `:dense`
- catchment tile size: `catchment_blocksize=50` (square tiles, `:blocksparse` only)

## Practical guidance

- Use `absuc` for additive error floors; `reluc` for proportional uncertainty.
- Keep `correlation_length` meaningfully smaller than domain size (as a rule of
  thumb, at least around 3x smaller than domain extent).
- Use `map_mc(...; seed)` or `Random.seed!` for reproducible runs, and
  [`aggr.sample_seeds`](@ref SeededSampling) to replay single draws.
- Start with small `n` while validating model setup; scale up after checks.

## Examples

- `examples/wwfr-simple.jl`: quick start
- `examples/randomly/source-uncertainty-sweep.jl`: source-vs-DEM uncertainty
  comparison and sensitivity sweep
- `examples/subglacially/ice-cap-full-workflow.jl`: subglacial deterministic+
  Monte Carlo workflow, including sink discovery and `ctch_sinks`
  partitioning for per-outlet flux distributions

From the `examples/` environment:

```julia
include("wwfr-simple.jl")
include("randomly/source-uncertainty-sweep.jl")
include("subglacially/ice-cap-full-workflow.jl")
```

See also: [Examples](@ref ExamplesPage), [Subglacially](@ref SubglaciallyGuide), and
[API Reference](@ref APIReference).

# Details

## Why reduction is needed

A Monte Carlo run can easily produce hundreds of large 2D outputs. Storing all
realizations is expensive and often unnecessary. Aggregation keeps only summary
statistics (means, frequencies, selected per-sample vectors), which is both
memory-efficient and directly useful for interpretation.

In WWFR wrappers, reduction happens in three stages:

1. `initialize()` initializes aggregate storage.
2. `aggregate!(aggr, sample_output)` updates aggregate values per realization.
3. `finalize!(aggr)` finalizes (typically divides accumulated maps by `n`).

`map_mc` calls initialization and finalization once each and returns the aggregate
storage extended by the per-draw seeds `sample_seeds` and the run's `(; seed, n)` in `runs`. Return values from the two
mutating callbacks are ignored.

## How outputs are reduced

### Catchment storage

Both wrappers return `aggr.catchments` as a three-dimensional Float16 array with
shape `(nx, ny, n_groups)`. The default is a `BlockArrays.BlockArray` containing
50×50×1 tiles (smaller at spatial edges). Untouched tiles share lazy zeros;
only tiles reached by a catchment are allocated. Thus for cases of catchments which 
occupy only a small-ish fraction of the domain, this sparse storage can decrease
 memory requirements considerably. Counts are accumulated in this
storage and normalized in place, so final probabilities remain tiled. Tile support
is the union over all samples, not just the last realization.

Set `catchment_blocksize` in either `make_fns_*` call to use square tiles of a
different size, for example `catchment_blocksize=25`. The default remains 50.
The block size only affects memory use and update performance, not the numerical
results. It is ignored when `catchment_storage=:dense`.

Use ordinary indexing, such as `aggr.catchments[x, y, group]`, and
`view(aggr.catchments, :, :, group)` for a zero-copy matrix view. Implicit zero is
valid zero membership, not missing data. Groups remain independent and may overlap.
The deterministic `Subglacially` output still contains the same packed Boolean masks.

Set `catchment_storage=:dense` in either `make_fns_*` call to obtain a conventional
`Array{Float16,3}` instead. This changes only membership storage, not sampling,
routing, flux records, other aggregate fields, or precision. Float16 counts are exact
through 2048 samples; final probabilities are rounded to Float16 as before.

The tiled output is intended for reading. A nonzero scalar write into an untouched
lazy tile is not supported; use `Array(aggr.catchments)` if a conventional editable
array is needed. Slicing, generic array operations and plotting can materialize dense
storage: crop/stride views before converting or plotting large grids. The reducer's
updates and finalization explicitly avoid these materializations.

### Subaerial

The `aggregate!` function returned by `make_fns_subaerial` accumulates:
- `areas_total += output.area`
- `stream_length += output.slen`
- `catchments[:, :, i] += catchment(output.dir, ctch_sinks[i])`
- `catchment_fluxes[i]` stores one scalar per sample (not averaged in place)

At the finalize step map-style fields are normalized by `n_samples` (so they are
means/frequencies) and flux vectors remain per-sample records by design.

### Subglacial

The `aggregate!` function returned by `make_fns_subglacial` accumulates:
routed maps and diagnostics (`areas_total`,
`lake_depth_*`, `lake_mask_*`, `sc_locs`, `kappas`, `catchments`) and appends
sink-flux records to vectors (`catchment_fluxes.total/dissipation/pressmelt`).

Catchments may overlap. Membership is accumulated only at true mask cells, using
Float16 counts and in-place normalization. Each group retains a full-grid BitMatrix
per realization; the aggregate uses the catchment storage described above.

At the finalize step map-style fields are normalized by `n_samples` (so they are
means/frequencies) and flux vectors remain per-sample records by design.

When `ctch_sinks` is non-empty, `aggr.catchment_fluxes` has subglacial-specific
structure:
- `aggr.catchment_fluxes` is a named tuple
  `(total, dissipation, pressmelt)`.
- Each field is a `Vector` with length `length(ctch_sinks)`.
- Element `i` of each field is a `Vector{Float32}` with length `n_samples`,
  containing the per-realization flux for outlet group `i`.

So for subglacial runs, the total-flux distribution at outlet group `i` is
accessed as `aggr.catchment_fluxes.total[i]`.
This differs from the subaerial wrapper, where per-outlet total fluxes are
stored directly as `aggr.catchment_fluxes[i]` (no `.total`).

Minimal usage pattern:

```julia
using Statistics

for i in eachindex(ctch_sinks)
    fluxes = aggr.catchment_fluxes.total[i]   # Vector{Float32}, length n_samples
    println("Outlet $i: mean=$(mean(fluxes)), std=$(std(fluxes))")
end
```

## `ctch_sinks`: what it means

`ctch_sinks` defines *sink groups*, as described in [Subglacially: Defining outlet groups](@ref "Defining outlet groups (`ctch_sinks`)"), for which WWFR reports catchment membership
and integrated fluxes.

Each element of `ctch_sinks` is a collection of sink cells (typically a
`Vector{CartesianIndex}` or `CartesianIndices`). For each Monte Carlo sample,
WWFR computes the full upstream catchment draining to each sink group.
You can pass multiple groups, e.g. upper/lower terminus sectors, to compare
how uncertainty redistributes flux between outlets.

This enables statistics like:

- probability that a cell drains to outlet group `i` (`aggr.catchments[:, :, i]`),
- distribution of total flux entering outlet group `i`
  (`aggr.catchment_fluxes[i]` in subaerial, and
  `aggr.catchment_fluxes.total[i]` in subglacial).


## Defining custom `make_fns_*`

The built-in `make_fns_subaerial`/`make_fns_subglacial` are templates. If your
model has different outputs, constraints, or diagnostics, define your own callbacks:

- `model(args...)`
- `sample(seed)`
- `initialize()`
- `aggregate!(aggr, out)`
- `finalize!(aggr)`

then call `map_mc(model, sample, initialize, aggregate!, n)`.

Minimal skeleton:

```julia
model(a, b) = my_forward_model(a, b)
sample(seed) = (draw_a(WWFR.field_rng(seed, :a)), draw_b(WWFR.field_rng(seed, :b)))

function initialize()
    return (sumfield = Ref(0.0), n = Ref(0))
end

function aggregate!(aggr, out)
    aggr.sumfield[] += out.metric
    aggr.n[] += 1
    return aggr
end

function finalize!(aggr)
    aggr.sumfield[] /= aggr.n[]
    return aggr
end
```

`initialize` creates storage once at the beginning of the Monte Carlo run.
`aggregate!` updates it after each forward model evaluation, and `finalize!`
normalizes the result at the end. `initialize` must return a named tuple; use mutable
storage (arrays, `Ref`s, or a mutable struct) for values updated in place. `sample` must
draw all its random numbers from RNGs made from `seed`, see
[Seeded sampling and replay](@ref SeededSampling).

`map_mc` currently runs samples sequentially.

To use [`combine!`](@ref WhereTheWaterFlows.Randomly.combine!) with a custom
aggregate, follow its convention: arrays with two or more dimensions and numeric `Ref`s
hold sums, vectors hold per-draw records.

## [Long runs: checkpoints, combining and hinges](@id LongRuns)

`map_mc` returns the aggregate unfinalized, i.e. with sums and counts. Thus runs can be
continued and merged, and `finalize!` is called once at the end; a second call errors.

- **Checkpoints**: `map_mc(...; checkpoint="run.jls")` saves the aggregate every
  `checkpoint_every` draws. After an interrupt (e.g. Ctrl-C), the same call continues from
  the checkpoint, with the run's seed (`aggr.runs`); a larger `n` runs more draws.
  `deserialize("run.jls")` gives the draws done so far. An aggregate in memory continues
  the same way: `map_mc(..., 200; aggr)` adds draws up to 200 to `aggr` in place.
- **Combining**: `combine!(a, b)` adds run `b` to `a`, e.g. two halves run separately or
  on different machines. Give the runs different seeds; `runs` then lists both, with
  their numbers of draws, in the order of `sample_seeds`.

```@example randomly
a = WWFR.map_mc(model, sample, initialize, aggregate!, 10; seed=1, progressmeter=false)
b = WWFR.map_mc(model, sample, initialize, aggregate!, 10; seed=2, progressmeter=false)
WWFR.combine!(a, b)
finalize!(a)
a.n_samples[]
```

- **Hinges**: with `hinges=true`, the wrappers pair the draws (1,2), (3,4), ... and
  record where the water switching outlet between the two draws of a pair leaves its
  contested area, see [`find_hinges`](@ref WhereTheWaterFlows.find_hinges). The outlets
  are the `ctch_sinks`, so they must consist of sink cells; the baseline `source` is used.
  `hinge_pairs` holds the result of each pair. Pairs must not span runs, so with hinges
  `combine!` only takes runs with an even number of draws.

## [Seeded sampling and replay](@id SeededSampling)

`map_mc` gives each draw its own `UInt64` seed and calls `sample(seed)`. The seeds are
stored in `aggr.sample_seeds` (in accumulation order, matching the per-sample flux
vectors), so any draw can be replayed on its own. Continuing with the functions from
above:

```@example randomly
# Replay draw 3 on its own
replayed = model(sample(aggr.sample_seeds[3])...)

# It reproduces the recorded catchment flux of draw 3
single = initialize()
aggregate!(single, replayed)
@assert single.catchment_fluxes[1] == aggr.catchment_fluxes[1][3:3]
```

The seeds are nested in two levels:

1. The per-draw seeds are taken, before any sampling, from the stream `Xoshiro(seed)` of
   the run's seed (`map_mc(...; seed)`, stored in `aggr.runs`; picked with Julia's
   global RNG if not given, here as seeded by `Random.seed!` above). So draw `k` gets the
   same seed whatever `n` is.
2. Within a draw, each field gets its own RNG
   [`WWFR.field_rng`](@ref WhereTheWaterFlows.Randomly.field_rng)`(seed, name)`, made
   from the draw seed and the field name only. The names of the built-in wrappers are:

| Wrapper | Field names |
|---|---|
| `make_fns_subaerial` | `:dem, :source` |
| `make_fns_subglacial` | `:surface, :bed, :floatfrac, :source` |

Thus a field's noise in draw `k` does not change when other uncertain fields are added or
removed; this allows paired comparisons of runs that differ in one uncertain field.
Changing `absuc` or `reluc` rescales the same noise. The same seed gives the same field
only for the same grid, kernel, correlation length, precision and code/package versions,
so record those along with the seeds. Zero uncertainty consumes no random numbers.

A custom sampler takes the seed and makes its RNGs from it, for instance with `field_rng`:

```@example custom_seeded_sampling
using WhereTheWaterFlows
const WWFR = WhereTheWaterFlows.Randomly

sample(seed) = (randn(WWFR.field_rng(seed, :forcing)),)
initialize() = (; values=Float64[])
aggregate!(aggr, value) = push!(aggr.values, value)
aggr = WWFR.map_mc(identity, sample, initialize, aggregate!, 3;
                   seed=42, progressmeter=false)
@assert aggr.values[2] == only(sample(aggr.sample_seeds[2]))
```


