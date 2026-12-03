module Randomly
using Test
using Random
using WhereTheWaterFlows

const WWFR = WhereTheWaterFlows.Randomly
const WWFS = WhereTheWaterFlows.Subglacially
const WWF = WhereTheWaterFlows

@testset "Monte Carlo callback lifecycle" begin
    for n in (1, 3)
        events = Symbol[]
        storage = (sum=Ref(0.0), n=Ref(0))
        initialize() = (push!(events, :initialize); storage)
        sample(seed) = (push!(events, :sample); (2.0, 3.0))
        model(a, b) = (push!(events, :model); a + b)
        function aggregate!(aggr, out)
            push!(events, :aggregate)
            aggr.sum[] += out
            aggr.n[] += 1
            return nothing
        end
        function finalize!(aggr)
            push!(events, :finalize)
            aggr.sum[] /= aggr.n[]
            return nothing
        end
        # map_mc does not finalize
        aggr = WWFR.map_mc(model, sample, initialize, aggregate!, n;
                          progressmeter=false)
        @test aggr.sum === storage.sum && aggr.n === storage.n
        @test length(aggr.sample_seeds) == n
        @test aggr.sum[] == 5.0n
        @test aggr.n[] == n
        @test events == [:initialize; repeat([:sample, :model, :aggregate], n)]
        finalize!(aggr)  # explicit, not done by map_mc
        @test aggr.sum[] == 5.0
        @test events[end] == :finalize
    end
end

include("blocksparse.jl")

const _offset = [0.2, 0.5]

"DEM with a few more maxs and mins. NaN masked edge."
function peaks2_nan_edge(n=100, randfac=0.0)
    coords = range(-pi+_offset[1], pi-_offset[2], length=n)
    dem = sin.(coords) .* cos.(coords') .-
        0.7*(sin.(coords .+ 1) .* cos.(coords')).^8 .+
        0.01 * (coords .+ coords') .+
        randfac * randn(n, n)
    outflow = dem[n÷2, 1]
    dem[1, :] .= NaN
    dem[end, :] .= NaN
    dem[:, 1] .= NaN
    dem[:, end] .= NaN
    dem[n÷2, 1] = outflow
    return coords, dem
end

"Smooth ice-surface DEM"
function icesurf_nan_edge(n=100, randfac=0.0)
    coords = range(-pi+_offset[1], pi-_offset[2], length=n)
    dem = 0.05 * coords .+ (0.05 * coords') .+ 4 .+ randfac * randn(n, n)

    outflow = dem[n÷2, 1]
    dem[1, :] .= NaN
    dem[end, :] .= NaN
    dem[:, 1] .= NaN
    dem[:, end] .= NaN
    dem[n÷2, 1] = outflow
    return coords, dem
end

@testset "GRF" begin
    @testset "find_next_2357" begin
        @test WWFR.find_next_2357(11) == 12
        @test WWFR.find_next_2357(23) == 24
        @test WWFR.find_next_2357(100) == 100
    end

    @testset "kernels and sampler" begin
        nx, ny, len = 61, 63, 5.0
        g_kernel = WWFR.gaussian_kernel(nx, ny, len)
        e_kernel = WWFR.exponential_kernel(nx, ny, len)
        @test maximum(g_kernel) == 1
        @test maximum(e_kernel) == 1

        sa_gaussian = WWFR.make_grf_sampler(128, 128, WWFR.gaussian_kernel, 10.0)
        sa_exponential = WWFR.make_grf_sampler(128, 128, WWFR.exponential_kernel, 10.0)
        sa_planned = WWFR.make_grf_sampler(128, 128, WWFR.gaussian_kernel, 10.0;
                                           fftw_plan=:estimate)
        @test size(sa_gaussian(Xoshiro(1))) == (128, 128)
        @test size(sa_exponential(Xoshiro(1))) == (128, 128)
        @test size(sa_planned(Xoshiro(1))) == (128, 128)
    end
end

@testset "Zero-uncertainty sampling" begin
    field = Float32[1 2; NaN -3]
    original = copy(field)
    unused_kernel(args...) = error("Zero uncertainty must not build a GRF kernel")
    for (absuc, reluc) in ((0, 0), (zeros(Float32, 2, 2), 0),
                           (0, zeros(Float32, 2, 2)),
                           (zeros(Float32, 2, 2), zeros(Float32, 2, 2)))
        for bounds in ((-Inf, Inf), (2.0, 3.0), (-3.0, -2.0))
            uc = WWFR.Uncertainty(; absuc, reluc, abs_bounds=bounds,
                                   covariance_fn=unused_kernel)
            sampler = WWFR.make_sampler(1.0, field, uc)
            @test iszero(sampler(Random.default_rng()))
            result = WWFR.make_field_realization(Random.default_rng(), field, sampler, uc)
            @test isequal(result, field .+ Float32(clamp(0.0, bounds...)))
            @test eltype(result) == Float32
            @test result !== field
            result[1, 1] = 100
            @test isequal(field, original)
            @test isequal(WWFR.make_field_realization(Random.default_rng(), field, sampler, uc),
                          field .+ Float32(clamp(0.0, bounds...)))
        end
    end

    # Neither constructing nor invoking a zero-uncertainty sampler consumes RNG draws.
    Random.seed!(42)
    expected_draw = rand()
    Random.seed!(42)
    uc = WWFR.Uncertainty()
    sampler = WWFR.make_sampler(1.0, field, uc)
    WWFR.make_field_realization(Random.default_rng(), field, sampler, uc)
    @test rand() == expected_draw

    # A nonzero entry in either uncertainty field still takes the GRF path.
    nonzero = Float32[0 0; 0 1]
    for (absuc, reluc) in ((nonzero, 0), (0, nonzero))
        uc = WWFR.Uncertainty(; absuc, reluc, correlation_length=0.1,
                               covariance_fn=unused_kernel)
        @test_throws ErrorException WWFR.make_sampler(1.0, field, uc)
    end
end

@testset "Subglacial flotation input validation" begin
    surface = fill(10.0, 3, 3)
    bed = zeros(3, 3)
    source = ones(3, 3)
    uc = WWFR.Uncertainty()
    @test_throws MethodError WWFR.make_fns_subglacial(
        1.0, surface, uc, bed, uc, 1.0, uc, source, uc, [])
    @test_throws DimensionMismatch WWFR.make_fns_subglacial(
        1.0, surface, uc, bed, uc, ones(2, 3), uc, source, uc, [])
end

@testset "Subglacial lake-volume reducer" begin
    fixed_depth = Float32[20 30; 10 0]
    free_depth = Float32[30 10; 0 20]
    shallow = Float32[10 0; 5 10]
    field = zeros(Float32, 2, 2)
    uc = WWFR.Uncertainty()

    for (dx, volume) in ((500.0, 12_500_000f0), (1000.0, 50_000_000f0))
        (; initialize, aggregate!, finalize!) = WWFR.make_fns_subglacial(
            dx, field, uc, field, uc, ones(Float32, 2, 2), uc, field, uc,
            [[CartesianIndex(1, 1)]]; min_lake_depth=10.0)
        aggr = initialize()
        # Synthetic model outputs isolate aggregation from routing physics.
        for (fixed, free) in ((fixed_depth, free_depth), (shallow, shallow))
            output = (
                routing=(area=(total=fill(2f0, 2, 2), extra=fill(3f0, 2, 2),
                               dissipation_melt_rate=fill(4f0, 2, 2),
                               pressure_melt_rate=fill(5f0, 2, 2)),),
                pressmelt=(sc_locs=trues(2, 2), kappas=fill(6f0, 2, 2)),
                lakes=(depth_fixed_surface=fixed, depth_free_surface=free),
                sink_catchments=(masks=[trues(2, 2)],
                                fluxes=(total=[7f0], dissipation=[8f0], pressmelt=[9f0])))
            aggregate!(aggr, (nothing, output))
        end
        # Equality to the threshold is excluded; a sample with no qualifying
        # cells contributes zero. Finalization must not average or rescale volumes.
        @test aggr.lake_vol_fixed_surface == Float32[volume, 0]
        @test aggr.lake_vol_free_surface == Float32[volume, 0]
        finalize!(aggr)
        @test aggr.n_samples[] == 2
        @test aggr.lake_vol_fixed_surface == Float32[volume, 0]
        @test aggr.lake_vol_free_surface == Float32[volume, 0]
        @test aggr.lake_depth_fixed_surface == (fixed_depth .+ shallow) ./ 2
        @test aggr.lake_depth_free_surface == (free_depth .+ shallow) ./ 2
        @test aggr.lake_mask_fixed_surface == Float32[0.5 0.5; 0 0]
        @test aggr.lake_mask_free_surface == Float32[0.5 0; 0 0.5]
        @test aggr.areas_total == fill(2f0, 2, 2)
        @test aggr.areas_extra == fill(3f0, 2, 2)
        @test aggr.melt_rate == fill(9f0, 2, 2)
        @test aggr.catchment_fluxes == (total=[Float32[7, 7]],
                                       dissipation=[Float32[8, 8]],
                                       pressmelt=[Float32[9, 9]])
    end
end

@testset "Stochastic Subglacial" begin
    n = 100
    x, beddem = peaks2_nan_edge(n)
    x, surfdem = icesurf_nan_edge(n)
    x = x .* 10000
    dx = step(x)
    beddem .*= 20
    surfdem .*= 100
    y = x
    mask = fill!(similar(surfdem, Bool), true)

    source = fill!(similar(surfdem), 1) / dx^2
    floatfrac = fill!(similar(surfdem), 1)
    ctch_sinks = [CartesianIndices((1:10, 1:length(y)))[:], CartesianIndices((1:10, 1:length(y)÷2))[:]]

    surfdem_uc = WWFR.Uncertainty(absuc=0, reluc=0.0, correlation_length=1e4)
    beddem_uc = WWFR.Uncertainty(absuc=0, reluc=0.0, correlation_length=1e3)
    floatfrac_uc = WWFR.Uncertainty(absuc=0, reluc=0.0, correlation_length=1e3)
    source_uc = WWFR.Uncertainty()

    (; model, sample, initialize, aggregate!, finalize!) = WWFR.make_fns_subglacial(dx,
                                                      surfdem, surfdem_uc,
                                                      beddem, beddem_uc,
                                                      floatfrac, floatfrac_uc,
                                                      source, source_uc,
                                                      ctch_sinks;
                                                      mask)

    # reluc==0 should be deterministic and match direct WWFS call
    input, output = model(sample()...)
    out_ref = WWFS.waterflows_subglacial(surfdem, beddem, dx, floatfrac, source, mask;
                                         ctch_sinks=ctch_sinks,
                                         gamma=0,
                                         rhow=WWFS.RHOW,
                                         rhoi=WWFS.RHOI,
                                         drain_pits=true,
                                         bnd_as_sink=true,
                                         nan_as_sink=true)
    @test output.routing.dir == out_ref.routing.dir
    @test output.routing.c == out_ref.routing.c
    @test output.pressmelt.kappas == out_ref.pressmelt.kappas

    aggr = WWFR.map_mc(model, sample, initialize, aggregate!, 3)
    finalize!(aggr)
    @test size(aggr.areas_total) == size(surfdem)
    @test size(aggr.lake_depth_free_surface) == size(surfdem)
    @test length(aggr.catchment_fluxes.total) == length(ctch_sinks)
    @test aggr.n_samples[] == 3
end

@testset "Subaerial catchment flux mass balance" begin
    dem = [Float64(i + j) for i in 1:5, j in 1:5]
    dx = 3.0
    baseline = ones(size(dem))
    sinks = WWF.waterflows(dem).sinks
    # Including an upstream point in the all-outlets group must not count it twice.
    groups = [sinks, [sinks; CartesianIndex(3, 3)], [CartesianIndex(3, 3)], CartesianIndex{2}[]]
    (; model, initialize, aggregate!) = WWFR.make_fns_subaerial(
        dx, dem, WWFR.Uncertainty(), baseline, WWFR.Uncertainty(), groups)
    aggr = initialize()
    expected = zeros(Float16, size(dem)..., length(groups))
    for scale in (1.0, 2.0)
        source = scale .* reshape(collect(1.0:25.0), size(dem))
        res = model(dem, source)
        aggregate!(aggr, res)
        out = res[2]
        total = sum(source) * dx^2
        @test aggr.catchment_fluxes[1][end] ≈ total
        @test aggr.catchment_fluxes[2][end] ≈ total
        @test aggr.catchment_fluxes[1][end] ≈ sum(out.area[sinks])
        @test aggr.catchment_fluxes[3][end] ≈ out.area[3, 3]
        for (i, group) in enumerate(groups)
            c = WWF.catchment(out.dir, group)
            @views expected[:,:,i] .+= c
            @test aggr.catchment_fluxes[i][end] ≈ sum(source[c]) * dx^2
        end
        @test aggr.catchments == expected
    end
    @test aggr.catchment_fluxes[1][2] ≈ 2 * aggr.catchment_fluxes[1][1]

    # Reuse the same scratch storage with a different direction field.
    res = model(reverse(dem; dims=1), baseline)
    aggregate!(aggr, res)
    for (i, group) in enumerate(groups)
        c = WWF.catchment(res[2].dir, group)
        @views expected[:,:,i] .+= c
        @test aggr.catchment_fluxes[i][end] ≈ sum(baseline[c]) * dx^2
    end
    @test aggr.catchments == expected
end

@testset "Stochastic Subaerial" begin
    n = 60
    _, dem = peaks2_nan_edge(n)
    dx = 100.0
    source = fill!(similar(dem), 1.0) / dx^2
    ctch_sinks = [CartesianIndices((2:2, 2:n-1))[:]]

    dem_uc = WWFR.Uncertainty(absuc=0, reluc=0.0, correlation_length=10.0)
    source_uc = WWFR.Uncertainty()

    (; model, sample, initialize, aggregate!, finalize!) = WWFR.make_fns_subaerial(dx,
                                                     dem, dem_uc,
                                                     source, source_uc,
                                                     ctch_sinks)

    input, output = model(sample()...)
    out_ref = WWF.waterflows(dem, source .* dx^2; drain_pits=true, bnd_as_sink=true, nan_as_sink=true)

    @test output.dir == out_ref.dir
    @test output.c == out_ref.c
    @test output.slen == out_ref.slen

    aggr = WWFR.map_mc(model, sample, initialize, aggregate!, 3)
    finalize!(aggr)
    @test size(aggr.areas_total) == size(dem)
    @test size(aggr.catchments, 3) == length(ctch_sinks)
    @test aggr.n_samples[] == 3
end

include("seeding.jl")
include("combine.jl")
end
