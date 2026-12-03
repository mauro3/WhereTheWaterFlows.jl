using Serialization

@testset "Explicit GRF RNGs" begin
    nx, ny, len = 24, 22, 2.0
    for T in (Float32, Float64), kernel in (WWFR.gaussian_kernel, WWFR.exponential_kernel)
        plain = WWFR.make_grf_sampler(nx, ny, kernel, len; T)
        ker = WWFR.make_kernel(kernel, nx, ny, T(len))
        expected = WWFR.eq18(Xoshiro(73), nx, ny, T(len), ker)
        @test plain(Xoshiro(73)) == expected
        @test plain(Xoshiro(73)) == plain(Xoshiro(73))
        @test plain(Xoshiro(73)) != plain(Xoshiro(74))
        @test eltype(expected) == T
        @test plain(MersenneTwister(73)) == plain(MersenneTwister(73))
        for fftw_plan in (:estimate, :measure)
            Random.seed!(198)
            next_global = rand()
            Random.seed!(198)
            planned = WWFR.make_grf_sampler(nx, ny, kernel, len; T, fftw_plan)
            actual = planned(Xoshiro(73))
            @test rand() == next_global # neither planning nor explicit sampling consumes it
            @test actual == planned(Xoshiro(73))
            @test actual ≈ expected
            @test eltype(actual) == T
        end
    end

    field = reshape(collect(1.0:528.0), nx, ny)
    for bounds in ((-Inf, Inf), (2.0, 3.0))
        uc = WWFR.Uncertainty(;abs_bounds=bounds)
        sampler = WWFR.make_sampler(1.0, field, uc)
        rng = Xoshiro(52)
        next_draw = rand(copy(rng))
        @test WWFR.make_field_realization(rng, field, sampler, uc) ==
              field .+ clamp(0.0, bounds...)
        @test rand(rng) == next_draw
    end
    uc = WWFR.Uncertainty(absuc=0.3, reluc=0.2, correlation_length=2.0,
                          abs_bounds=(-0.5, 0.5))
    sampler = WWFR.make_sampler(1.0, field, uc)
    noise = sampler(Xoshiro(73))
    @test WWFR.make_field_realization(Xoshiro(73), field, sampler, uc) ==
          field .+ clamp.(noise .* (0.3 .+ 0.2 .* field), -0.5, 0.5)
end

@testset "Per-field RNGs" begin
    @test WWFR.field_rng(73, :bed) == WWFR.field_rng(UInt64(73), :bed)
    @test rand(WWFR.field_rng(73, :bed)) == rand(WWFR.field_rng(73, :bed))
    @test rand(WWFR.field_rng(73, :bed)) != rand(WWFR.field_rng(74, :bed))
    @test rand(WWFR.field_rng(73, :bed)) != rand(WWFR.field_rng(73, :surface))
    # Pinned value: changing it breaks replay of recorded seeds.
    @test rand(WWFR.field_rng(42, :bed), UInt64) == rand(Xoshiro([UInt64(42); codeunits("bed")]), UInt64)
    @test_throws InexactError WWFR.field_rng(-1, :bed)
end

@testset "Per-draw seeds" begin
    sample(seed) = (seed,)
    initialize() = (;values=UInt64[])
    aggregate!(aggr, value) = push!(aggr.values, value)
    run(n; kw...) = WWFR.map_mc(identity, sample, initialize, aggregate!, identity, n;
                                progressmeter=false, kw...)
    a = run(5; seed=42)
    @test a.sample_seeds isa Vector{UInt64}
    @test a.values == a.sample_seeds # each draw gets its recorded seed
    @test a.sample_seeds == rand(Xoshiro(42), UInt64, 5)
    @test allunique(a.sample_seeds)
    @test run(3; seed=42).sample_seeds == a.sample_seeds[1:3] # independent of n
    @test run(5; seed=43).sample_seeds != a.sample_seeds
    Random.seed!(7)
    b = run(3)
    Random.seed!(7)
    @test run(3).sample_seeds == b.sample_seeds # global RNG reproduces the run
    @test run(3).sample_seeds != b.sample_seeds
    c = run(2; seeds=a.sample_seeds[[4, 2]])
    @test c.sample_seeds == c.values == a.sample_seeds[[4, 2]]

    @test_throws ArgumentError run(2; seed=1, seeds=a.sample_seeds[1:2])
    @test_throws DimensionMismatch run(3; seeds=a.sample_seeds[1:2])
    @test_throws ArgumentError WWFR.map_mc(identity, sample, () -> UInt64[],
        aggregate!, identity, 1; progressmeter=false)
    @test_throws ArgumentError WWFR.map_mc(identity, sample, () -> (;sample_seeds=UInt64[]),
        aggregate!, identity, 1; progressmeter=false)
end

@testset "Seeded routing samples and replay" begin
    nx, ny, dx = 24, 22, 100.0
    bed = [1000.0-5i-j for i in 1:nx, j in 1:ny]
    surface = bed .+ 100.0
    ff = fill(0.97, nx, ny)
    source = fill(1e-8, nx, ny)
    baselines = copy.((surface, bed, ff, source))
    groups = [WWF.waterflows(bed).sinks]
    uncertain = WWFR.Uncertainty(absuc=0.1, correlation_length=200.0)
    ff_uc = WWFR.Uncertainty(absuc=0.001, correlation_length=200.0)
    source_uc = WWFR.Uncertainty(reluc=0.1, correlation_length=200.0)
    fixed = WWFR.Uncertainty()
    for kind in (:subaerial, :subglacial)
        build(src_uc; gamma=0.0) = kind == :subaerial ?
            WWFR.make_fns_subaerial(dx, bed, uncertain, source, src_uc, groups) :
            WWFR.make_fns_subglacial(dx, surface, uncertain, bed, uncertain,
                ff, ff_uc, source, src_uc, groups; gamma)
        fns = build(source_uc)
        names = kind == :subaerial ? (:dem, :source) : (:surface, :bed, :floatfrac, :source)
        seed73, seed1000 = UInt64(73), UInt64(1000)
        sample73 = fns.sample(seed73)
        # independent of the global RNG and of earlier draws
        fns.sample(seed1000)
        randn(100)
        @test sample73 == fns.sample(seed73)
        @test sample73 != fns.sample(seed1000)
        @test fns.sample() != fns.sample() # default seed is random
        # each field uses its own named RNG
        uc = kind == :subaerial ? (uncertain, source_uc) : (uncertain, uncertain, ff_uc, source_uc)
        base = kind == :subaerial ? (bed, source) : (surface, bed, ff, source)
        for (k, name) in enumerate(names)
            sampler = WWFR.make_sampler(dx, base[k], uc[k])
            @test sample73[k] == WWFR.make_field_realization(WWFR.field_rng(seed73, name),
                                                             base[k], sampler, uc[k])
        end
        # Task scheduling and disabled source uncertainty do not shift other fields.
        tasks = [Threads.@spawn fns.sample(s) for s in UInt64.(1:3)]
        @test fetch.(tasks) == fns.sample.(UInt64.(1:3))
        fixed_source = build(fixed).sample(seed73)
        @test fixed_source[1:end-1] == sample73[1:end-1]
        @test fixed_source[end] == source
        @test build(source_uc;gamma=-0.31).sample(seed73) == sample73

        aggr = WWFR.map_mc(fns.model, fns.sample, fns.initialize,
            fns.aggregate!, fns.finalize!, 3; seed=42, progressmeter=false)
        @test aggr.n_samples[] == length(aggr.sample_seeds) == 3
        # Compare each recorded flux and the final maps to independent direct replay.
        manual = fns.initialize()
        for s in aggr.sample_seeds
            fns.aggregate!(manual, fns.model(fns.sample(s)...))
        end
        fns.finalize!(manual)
        for key in keys(manual)
            a, b = getproperty(aggr, key), getproperty(manual, key)
            if key == :n_samples
                @test a[] == b[]
            elseif key == :catchments
                @test Array(a) == Array(b)
            else
                @test isequal(a, b)
            end
        end
        reversed = WWFR.map_mc(fns.model, fns.sample, fns.initialize,
            fns.aggregate!, fns.finalize!, 3; seeds=reverse(aggr.sample_seeds),
            progressmeter=false)
        fluxes(a) = kind == :subaerial ? a.catchment_fluxes : a.catchment_fluxes.total
        @test fluxes(reversed) == reverse.(fluxes(aggr))
        buffer = IOBuffer()
        serialize(buffer, aggr)
        seekstart(buffer)
        restored = deserialize(buffer)
        @test restored.sample_seeds == aggr.sample_seeds
        @test fns.sample(restored.sample_seeds[2]) == fns.sample(aggr.sample_seeds[2])
    end
    @test (surface, bed, ff, source) == baselines
end
