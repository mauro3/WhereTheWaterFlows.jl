@testset "fill_dem" begin
    # TODO: need more fill tests
    dx = 0.1
    xs = -1.5:dx:1
    ys = -0.5:dx:3.0
    dem = dem1.(xs, ys', withpit=true)
    area, slen, dir, nout, nin, sinks, pits, c, bnds = WWF.waterflows(dem, bnd_as_sink=true)
    demf = WWF.fill_dem(dem, sinks, dir)
    @test sum(demf.-dem) ≈ 2.1499674517313414
    @test sum(demf.-dem .> 0) == 40
    @test all([c[pits[cc]]==cc  for cc=axes(pits)[1]]) # pit in catchment of same color
    @test all([c[sinks[cc]]==cc  for cc=axes(sinks)[1]]) # sink in catchment of same color

    area2 = WWF.waterflows(dem, bnd_as_sink=true)[1]
    lakes = demf.>dem
    @test area[.!lakes]==area2[.!lakes]
end

@testset "catchment" begin
    for demfn in [peaks, peaks2, peaks2_nan, peaks2_nan_edge]
        xs, dem = demfn()
        ys = xs

        @test size(dem)==(length(xs), length(ys))
        area, slen, dir, nout, nin, sinks, pits, c, bnds = WWF.waterflows(dem; drain_pits=false);
        @test !isempty(pits)

        for cc in eachindex(pits)
            ij = pits[cc]
            @test catchment(dir, ij) == (c.==cc)
        end

        for (cc,dd) in zip(eachindex(pits), reverse(eachindex(pits)))
            ii, jj = pits[cc], pits[dd]
            @test catchment(dir, [ii,jj]) == ((c.==cc) .| (c.==dd))
        end

        ci = CartesianIndices((2:4,7:9))
        @test catchment(dir, ci) == catchment(dir, collect(ci)[:])

        @test catchment_flux(ones(size(dir)), catchment(dir, ci)) > 0
        @test catchment_flux(ones(size(dir)), c, 5) > 0
        @test catchment_flux(zeros(size(dir)), catchment(dir, ci)) == 0

        sinks = [CartesianIndices((2:4,7:9)), CartesianIndices((5:8,1:3))]
        ss = [collect(sinks[1])[:]; collect(sinks[2])[:]]
        labels = catchments(dir, sinks)
        @test (labels .> 0) == catchment(dir, ss)
        @test catchments(dir, reverse(sinks)) == ifelse.(labels .> 0, 3 .- labels, 0)

        @test length(unique(prune_catchments(c, 10))) < length(unique(c))
    end
end
@testset "catchments of nested groups" begin
    # 1×6 strip flowing right into the sink at 6; a "lake" at cell 3 lies on the way
    right = WWF.ind2dir(CartesianIndex(0, 1))
    dir = reshape([fill(right, 5); WWF.SINK], 1, 6)
    outlet, lake = [CartesianIndex(1, 6)], [CartesianIndex(1, 3)]
    @test vec(catchments(dir, [outlet, lake])) == [2, 2, 2, 1, 1, 1]
    @test vec(catchments(dir, [lake])) == [1, 1, 1, 0, 0, 0]
    @test_throws ArgumentError catchments(dir, fill(CartesianIndex{2}[], 256))
    @test_throws ArgumentError catchments(dir, [outlet, [lake; outlet]])
end
@testset "In-place catchment" begin
    dir = fill(WWF.ind2dir(CartesianIndex(1,0)), 5, 4)
    dir[end,:] .= WWF.SINK
    original = copy(dir)
    first_column = falses(5,4); first_column[:,1] .= true
    last_column = falses(5,4); last_column[:,4] .= true
    first_two = falses(5,4); first_two[:,1:2] .= true
    strided_parent = trues(10,8)
    strided = view(strided_parent, 1:2:9, 2:2:8)
    for mask in (trues(5,4), fill(true,5,4), view(trues(7,6), 2:6, 2:5), strided)
        catchment!(mask, dir, CartesianIndex(5,1))
        @test mask == first_column
        catchment!(mask, dir, (5,4))
        @test mask == last_column # previous catchment was cleared
        seeds = [CartesianIndex(5,1), CartesianIndex(3,1),
                 CartesianIndex(5,1), CartesianIndex(5,4)]
        catchment!(mask, dir, seeds)
        @test mask == (first_column .| last_column)
        catchment!(mask, dir, CartesianIndices((5:5,1:2)))
        @test mask == first_two
        catchment!(mask, dir, CartesianIndex{2}[])
        @test !any(mask)
    end
    @test all(strided_parent[2:2:end,:])
    @test all(strided_parent[:,1:2:end])
    @test catchment(dir, CartesianIndex(5,1)) == first_column
    @test catchment(dir, (5,4)) == last_column
    @test dir == original
    @test_throws DimensionMismatch catchment!(falses(4,4), dir, (5,1))
end

@testset "prune_catchments assigns zero to small catchments" begin
    c = [1 1 2; 1 1 3; 4 4 3]
    original = copy(c)
    @test prune_catchments(c, 2) == [1 1 0; 1 1 2; 3 3 2]
    @test prune_catchments(c, 3) == [1 1 0; 1 1 0; 0 0 0]
    @test prune_catchments(c, 5) == zeros(Int, size(c))
    @test prune_catchments(c, 4) == [1 1 0; 1 1 0; 0 0 0]
    @test prune_catchments(c, 1) == c
    @test prune_catchments([0 -1 2; 4 4 2], 2) == [0 -1 1; 2 2 1]
    @test c == original
    @test prune_catchments([0 2 2; 7 7 7], 0) == [0 1 1; 2 2 2]
    @test prune_catchments([0 2 2; 7 7 7], 3) == [0 0 0; 1 1 1]
    @test prune_catchments(zeros(Int, 2, 3), 2) == zeros(Int, 2, 3)
    @test prune_catchments(fill(-1, 2, 3), 2) == fill(-1, 2, 3)
    @test size(prune_catchments(zeros(Int, 0, 0), 2)) == (0, 0)
end

@testset "find_source_area_exits" begin
    # Column 1 flows to the sink (1,1); column 2 flows left into column 1.
    dir = fill(WWF.ind2dir(CartesianIndex(-1, 0)), 6, 2)
    dir[:, 2] .= WWF.ind2dir(CartesianIndex(0, -1))
    dir[1, 1] = WWF.SINK
    # Label 1 is left and re-entered along column 1; (1,2) is a sibling branch.
    labels = zeros(Int, 6, 2)
    labels[:, 1] = [0, 1, 2, 1, 1, 0]
    labels[1, 2] = 1
    source = ones(6, 2)
    out = WWF.find_source_area_exits(dir, [CartesianIndex(1, 1)], labels, source; nlabels=3)
    @test out.cells == CartesianIndex.([(2, 1), (3, 1), (1, 2)])
    @test out.labels == [1, 2, 1]
    @test out.flux == [3, 1, 1]
    @test out.source_flux == [4, 1, 0]
    @test out.visited_cells == 12
    @test_throws ArgumentError WWF.find_source_area_exits(dir, [CartesianIndex(1, 1)], -labels, source)

    # Duplicates are ignored; pits are accepted like sinks.
    dup = WWF.find_source_area_exits(dir, CartesianIndex.([(1, 1), (1, 1)]), labels, source;
                                     nlabels=3)
    @test dup == out
    pit = copy(dir); pit[1, 1] = WWF.PIT
    @test WWF.find_source_area_exits(pit, [CartesianIndex(1, 1)], labels, source; nlabels=3) == out
    # Non-sink cells (e.g. of a lake) are rejected.
    @test_throws ArgumentError WWF.find_source_area_exits(dir, CartesianIndex.([(1, 1), (3, 1)]),
                                                          labels, source)
end

@testset "outlet_labels and find_hinges" begin
    # 1×6 strip; routing a: cells 1-3 → sink 1, 4-6 → sink 6; routing b: divide moved to 2|3.
    left, right = WWF.ind2dir(CartesianIndex(0, -1)), WWF.ind2dir(CartesianIndex(0, 1))
    route(k) = reshape([j == 1 || j == 6 ? WWF.SINK : j <= k ? left : right for j in 1:6], 1, 6)
    sinks = CartesianIndex.([(1, 1), (1, 6)])
    outlets = [[sinks[1]], [sinks[2]]]
    # catchment colours `c` as from `waterflows`: colour k drains to sinks[k]
    routing(k) = (; dir=route(k), sinks, labels=WWF.outlet_labels([j <= k ? 1 : 2 for _ in 1:1, j in 1:6], sinks, outlets))
    a, b = routing(3), routing(2)
    @test vec(a.labels) == [1, 1, 1, 2, 2, 2] && vec(b.labels) == [1, 1, 2, 2, 2, 2]
    @test eltype(a.labels) == UInt8
    source = fill(2.0, 1, 6)
    h = WWF.find_hinges(a, b, source; nout=2)
    @test h.switched == 2              # cell 3 switches from outlet 1 to 2
    @test h.cells == CartesianIndex.([(1, 3), (1, 3)])  # it leaves cell 3 left in a, right in b
    @test h.flux == [2, 2] && h.from == [1, 1] && h.to == [2, 2] && h.state == [1, 2]
    # no switch: no hinges
    @test isempty(WWF.find_hinges(a, a, source).cells)
    # outlet cells must be sinks; unlabelled colours (pits) get 0
    @test_throws ArgumentError WWF.outlet_labels(ones(Int, 1, 6), sinks, [[CartesianIndex(1, 3)]])
    @test WWF.outlet_labels([1 2 3], sinks, outlets[1:1]) == UInt8[1 0 0]
end
