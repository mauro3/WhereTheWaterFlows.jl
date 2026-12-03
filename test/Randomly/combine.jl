@testset "Hinges, combine! and checkpoints" begin
    n = 40
    dem = [0.01i + 0.002j for i in 1:n, j in 1:n]
    edges = [CartesianIndices((1:1, 1:n)), CartesianIndices((n:n, 1:n)),
             CartesianIndices((2:n-1, 1:1)), CartesianIndices((2:n-1, n:n))]
    fns = WWFR.make_fns_subaerial(1.0, dem, WWFR.Uncertainty(absuc=0.2, correlation_length=5),
                                  ones(n, n), WWFR.Uncertainty(), edges; hinges=true)
    run(seed, n; kw...) = WWFR.map_mc(fns.model, fns.sample, fns.initialize, fns.aggregate!,
                                      n; seed, progressmeter=false, kw...)
    function same(a, b)
        keys(a) != keys(b) && return false
        all(keys(a)) do k
            a[k] isa Ref ? a[k][] == b[k][] : isequal(Array(a[k]), Array(b[k]))
        end
    end
    full = run(1, 4)
    seeds = full.sample_seeds

    # Draws (1,2) and (3,4) are paired, as by replaying them with find_hinges.
    @test length(full.hinge_pairs) == 2 && isnothing(full.hinge_pending[])
    routing(seed) = (r = fns.model(fns.sample(seed)...)[2];
                 (; r.dir, r.sinks, labels=WWF.outlet_labels(r.c, r.sinks, edges)))
    h = WWF.find_hinges(routing(seeds[1]), routing(seeds[2]), ones(n, n); nout=4)
    @test isequal(full.hinge_pairs[1], h)
    @test h.switched > 0 # the test needs some switching
    @test sum(full.hinge) ≈ 2sum(p.switched for p in full.hinge_pairs)

    # Two runs combine to the aggregate of all their draws.
    a, b = run(1, 2), run(2, 2)
    manual = fns.initialize()
    for s in [a.sample_seeds; b.sample_seeds]
        fns.aggregate!(manual, fns.model(fns.sample(s)...))
    end
    c = WWFR.combine!(a, b)
    @test c.runs == [(; seed=UInt64(1), n=2), (; seed=UInt64(2), n=2)]
    @test c.sample_seeds == [seeds[1:2]; run(2, 2).sample_seeds]
    @test same(merge(manual, (; c.sample_seeds, c.runs)), c)
    @test_throws ArgumentError WWFR.combine!(run(1, 1), run(2, 1)) # unpaired hinge draws
    @test_throws ArgumentError WWFR.combine!(run(1, 2), run(1, 2)) # the same draws

    # A checkpointed run continues with its seed, also for more draws, with the same result.
    path = tempname()
    run(1, 2; checkpoint=path, checkpoint_every=1)
    @test same(run(nothing, 4; checkpoint=path), full)
    @test_throws ArgumentError run(2, 4; checkpoint=path) # another seed
    @test_throws ArgumentError run(1, 3; checkpoint=path) # fewer draws than it holds
    serialize(path, c)                                     # combined runs cannot continue
    @test_throws ArgumentError run(nothing, 6; checkpoint=path)
    rm(path)

    # An aggregate in memory continues the same way.
    @test same(run(nothing, 4; aggr=run(1, 2)), full)
    run(1, 2; checkpoint=path)
    @test_throws ArgumentError run(nothing, 4; aggr=run(1, 2), checkpoint=path) # which one?
    rm(path)
    @test_throws ArgumentError run(nothing, 6; aggr=c)                         # combined

    # Finalize once, then no combining.
    fns.finalize!(full)
    @test full.finalized[]
    @test sum(full.hinge) ≈ sum(p.switched for p in full.hinge_pairs) / 2
    @test_throws ArgumentError fns.finalize!(full)
    @test_throws ArgumentError run(nothing, 6; aggr=full)                     # finalized
    @test_throws ArgumentError WWFR.combine!(full, run(2, 2))
end
