@testset "sos_consensus" begin
    rng = Xoshiro(7)
    a = randn(rng, 100)
    noisy(x) = x .+ 0.2 .* randn(rng, 100)
    a1, a2, a3 = noisy(a), noisy(a), -noisy(a)  # a3 is the mirror image of the pattern
    sosd = Dict("a1" => a1, "a2" => a2, "a3" => a3)

    c = sos_consensus(sosd, [["a1", "a2", "a3"]]; minmembers=1)
    @test c isa SOSConsensus
    @test c.labels == [1]
    @test c.members == [["a1", "a2", "a3"]]
    @test c.orientation == [[1, 1, -1]]  # mirror flipped, the first member keeps its sign
    @test c.consensus[:, 1] ≈ (a1 .+ a2 .- a3) ./ 3
    @test all(==(3), c.coverage)
    agreed = c.agreement[:, 1] .>= 0.5
    @test c.split[agreed, 1] == Int8.(sign.(c.consensus[agreed, 1]))
    @test all(iszero, c.split[.!agreed, 1])
    @test cor(c.consensus[:, 1], a) > 0.95

    # The labelling follows the first member: starting from the mirror flips the rest
    c3 = sos_consensus(sosd, [["a3", "a1", "a2"]]; minmembers=1)
    @test c3.orientation == [[1, -1, -1]]
    @test c3.split[:, 1] == -c.split[:, 1]

    # Cells without an SOS are left out of the mean, not counted as 0
    g1, g2 = copy(a1), copy(a2)
    g1[1:10] .= NaN
    g2[1:5] .= NaN
    gappy = Dict("g1" => g1, "g2" => g2)
    cg = sos_consensus(gappy, [["g1", "g2"]])
    @test cg.coverage[1:5, 1] == zeros(Int, 5)
    @test cg.coverage[6:10, 1] == ones(Int, 5)
    @test all(==(2), cg.coverage[11:end, 1])
    @test all(isnan, cg.consensus[1:5, 1])
    @test all(isnan, cg.agreement[1:5, 1])
    @test cg.consensus[6:10, 1] ≈ a2[6:10]
    @test cg.consensus[11:end, 1] ≈ (a1[11:end] .+ a2[11:end]) ./ 2
    @test all(iszero, cg.split[1:10, 1])  # below minmembers = 2, or not covered
    @test cg.split[11:end, 1] == Int8.(sign.(cg.consensus[11:end, 1]))
    cg1 = sos_consensus(gappy, [["g1", "g2"]]; minmembers=1)
    @test cg1.split[6:10, 1] == Int8.(sign.(a2[6:10]))

    # minagreement: one strong member against two weak ones sets the sign of the mean, but
    # only a third agree with it
    p = randn(rng, 100)
    strong, weak1, weak2 = copy(p), copy(p), copy(p)
    strong[1], weak1[1], weak2[1] = 9.0, -1.0, -1.0
    trio = Dict("s" => strong, "w1" => weak1, "w2" => weak2)
    ct = sos_consensus(trio, [["s", "w1", "w2"]])
    @test ct.consensus[1, 1] ≈ 7 / 3
    @test ct.agreement[1, 1] ≈ 1 / 3
    @test ct.split[1, 1] == 0
    @test sos_consensus(trio, [["s", "w1", "w2"]]; minagreement=0.3).split[1, 1] == 1

    # minsos: weak consensus cells are unresolved
    cs = sos_consensus(sosd, [["a1", "a2", "a3"]]; minsos=1.0)
    weakcells = abs.(c.consensus[:, 1]) .< 1
    @test any(weakcells)
    @test all(iszero, cs.split[weakcells, 1])
    @test cs.split[.!weakcells, 1] == c.split[.!weakcells, 1]

    # No consistent orientation: three patterns 120 degrees apart correlate at about -0.5
    # pairwise, and flipping any of them leaves one pair negative
    x, y = randn(rng, 100), randn(rng, 100)
    bad = Dict("u" => x, "v" => -0.5x .+ 0.866y, "w" => -0.5x .- 0.866y)
    @test_throws ArgumentError sos_consensus(bad, [["u", "v", "w"]])

    # A single-node group is its own split
    one = sos_consensus(sosd, [["a3"]]; minmembers=1)
    @test one.orientation == [[1]]
    @test one.split[:, 1] == Int8.(sign.(a3))

    @test_throws ArgumentError sos_consensus(sosd, [["a1"]]; minmembers=0)
    @test_throws ArgumentError sos_consensus(sosd, [["a1"]]; minagreement=1.5)
    @test_throws ArgumentError sos_consensus(sosd, [["a1"]]; minsos=-1)
    @test_throws ArgumentError sos_consensus(sosd, [["a1"]]; method=:kendall)
    @test_throws ArgumentError sos_consensus(sosd, [String[]])
end

@testset "sos_consensus of clusters" begin
    # Two tight groups of patterns and two on their own, as for `sos_clusters`
    rng = Xoshiro(5)
    a, b = randn(rng, 200), randn(rng, 200)
    noisy(x) = x .+ 0.1 .* randn(rng, 200)
    nodes = ["a1", "a2", "a3", "b1", "b2", "c", "d"]
    vectors = [noisy(a), noisy(a), -noisy(a), noisy(b), noisy(b), randn(rng, 200)]
    push!(vectors, randn(rng, 200))
    sosd = Dict(zip(nodes, vectors))
    clusters = sos_clusters(sos_distances(vectors), nodes; simcut=0.7)

    c = sos_consensus(sosd, clusters)
    @test size(c.split) == (200, 2)
    @test c.labels == [1, 2]
    groups = sos_cluster_sizes(clusters).members
    by_label = Dict(clusters.labels[id] => groups[id] for id in keys(groups))
    @test c.members == [by_label[1], by_label[2]]
    ia = findfirst(m -> "a1" in m, c.members)
    @test c.members[ia] == ["a1", "a2", "a3"]  # in the order of `clusters.nodes`
    @test c.orientation[ia] == [1, 1, -1]
    @test sprint(show, c) == "SOSConsensus(2 groups, 200 cells)"
    shown = sprint(show, MIME("text/plain"), c)
    @test startswith(shown, "SOSConsensus of 2 groups over 200 cells (minmembers = 2")
    @test occursin("a1, a2, a3 (flipped)", shown)
    @test occursin(r"A \d+, B \d+, unresolved \d+, not covered 0 cells", shown)

    # No clusters of more than one node: no groups
    alone = sos_clusters(sos_distances(vectors), nodes; simcut=0.9999)
    @test size(sos_consensus(sosd, alone).split) == (200, 0)

    # From an analysis result, on the toy data
    assemblage, tree = toy_data()
    res = node_metrics(assemblage, tree; nsims=99)
    cr = sos_consensus(res, [["root"]]; minmembers=1)
    @test size(cr.split) == (nsites(assemblage), 1)
    @test isequal(cr.consensus[:, 1], res.sos["root"])
    @test cr.split[:, 1] == [isnan(s) ? 0 : Int8(sign(s)) for s in res.sos["root"]]
end
