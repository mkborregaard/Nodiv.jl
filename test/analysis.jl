@testset "node analysis on toy data" begin
    assemblage, tree = toy_data()
    internal = [getnodename(tree, x) for x in traversal(tree, preorder) if !isleaf(tree, x)]
    others = setdiff(internal, TOY_ANALYSABLE)

    res = node_metrics(assemblage, tree; nsims=99)
    @test Set(keys(res.gnd)) == Set(internal)
    @test Set(keys(res.sos)) == Set(TOY_ANALYSABLE)
    for field in (:rms, :sd, :varying)
        @test Set(keys(getfield(res, field))) == Set(TOY_ANALYSABLE)
    end
    @test all(isnan, res.gnd[n] for n in others)
    for n in TOY_ANALYSABLE
        @test length(res.sos[n]) == nsites(assemblage)
        @test isnan(res.sos[n][1])  # every species present: the null cannot vary
        @test isnan(res.sos[n][30])  # empty site
        @test all(isfinite, (res.gnd[n], res.rms[n], res.sd[n]))
    end
    # clades X and Y live on opposite halves of the grid
    @test res.rms["root"] > 1.5
    @test res.nodes == internal
    @test sprint(show, res) == "NodeMetrics(11 internal nodes, 3 analysed, 30 cells)"
    for n in TOY_ANALYSABLE
        # rms and sd summarise the cells where the null varies, so they follow
        # from the SOS alone
        @test res.rms[n] == sos_rms(res.sos[n])
        @test res.sd[n] == sos_sd(res.sos[n])
        @test 0 < res.varying[n] < 1  # site 1 is occupied but cannot vary
    end

    ana = node_analysis(assemblage, tree; nsims=99)
    @test ana.nodes == internal
    @test Set(keys(ana.gnd)) == Set(internal)
    @test Set(keys(ana.sos)) == Set(TOY_ANALYSABLE)
    @test isnan.(ana.sos["X"]) == isnan.(res.sos["X"])

    sos_scores, gnd = process_node(assemblage, tree, "root"; nsims=99)
    @test length(sos_scores) == nsites(assemblage)
    @test isfinite(gnd)
    sos_scores, gnd = process_node(assemblage, tree, first(others); nsims=99)
    @test all(isnan, sos_scores)
    @test isnan(gnd)

    sims = simulate_descendants(get_clade(assemblage, tree, "root"), tree, "X"; nsims=20)
    @test size(sims) == (21, nsites(assemblage))
    @test sims[1, :] == richness(get_clade(assemblage, tree, "X"))
end

@testset "the varying share links the two readings of RMS-SOS" begin
    assemblage, tree = toy_data()
    clade = get_clade(assemblage, tree, "root")
    occupied = richness(clade) .> 0
    sims = simulate_descendants(clade, tree, "X"; nsims=99)
    sos_scores = sos(sims)
    share = Nodiv._varying_share(sos_scores, occupied)
    @test share ≈ count(isfinite, sos_scores) / count(occupied)
    @test share < 1
    # RMS-SOS over all occupied cells, the fixed ones counted as 0
    squares = [isfinite(s) ? s^2 : 0.0 for s in sos_scores[occupied]]
    @test sqrt(mean(squares)) ≈ sqrt(share) * sos_rms(sos_scores)
end

@testset "divergent_nodes" begin
    assemblage, tree = toy_data()
    res = node_metrics(assemblage, tree; nsims=99)
    above(d, t) = Set(n for (n, v) in d if !isnan(v) && v > t)

    @test Set(divergent_nodes(res)) == above(res.rms, 1.5)
    @test Set(divergent_nodes(res; threshold=0)) == Set(TOY_ANALYSABLE)
    @test Set(divergent_nodes(res; by=:gnd)) == above(res.gnd, 0.8)
    @test Set(divergent_nodes(res.gnd; threshold=0.5)) == above(res.gnd, 0.5)
    @test_throws ArgumentError divergent_nodes(res; by=:sd)

    # the result types give the nodes in tree order
    divergent = divergent_nodes(res; threshold=0)
    @test divergent == filter(in(Set(TOY_ANALYSABLE)), res.nodes)
    @test divergent_nodes(res; by=:gnd, threshold=-1) == divergent
    # a plain Dict has no tree: most divergent first
    ranked = divergent_nodes(res.rms; threshold=0)
    @test issorted([res.rms[n] for n in ranked]; rev=true)

    ana = node_analysis(assemblage, tree; nsims=99)
    @test Set(divergent_nodes(ana; threshold=0.5)) == above(ana.gnd, 0.5)
    @test divergent_nodes(ana; threshold=0) == filter(in(Set(TOY_ANALYSABLE)), ana.nodes)
end

@testset "node_scores and most_divergent" begin
    assemblage, tree = toy_data()
    res = node_metrics(assemblage, tree; nsims=99)
    ana = node_analysis(assemblage, tree; nsims=99)

    @test default_score(res) == :rms
    @test default_score(ana) == :gnd
    @test node_scores(res) === res.rms
    @test node_scores(res, :sd) === res.sd
    @test_throws ArgumentError node_scores(res, :pval)
    @test node_scores(ana) === ana.gnd
    @test_throws ArgumentError node_scores(res, :sos)
    @test_throws ArgumentError node_scores(ana, :rms)

    @test most_divergent(res) == argmax(n -> res.rms[n], TOY_ANALYSABLE)
    @test most_divergent(res; by=:gnd) == argmax(n -> res.gnd[n], TOY_ANALYSABLE)
    @test most_divergent(res, ["X", "Y"]) == argmax(n -> res.rms[n], ["X", "Y"])
    # nodes without a score are left out
    @test most_divergent(res, ["a", "X"]) == "X"
    @test_throws ArgumentError most_divergent(res, ["a"])
end

@testset "clade_richness" begin
    assemblage, tree = toy_data()
    richness_of = clade_richness(assemblage, tree)
    for node in ["root", "X", "Y", "a"]
        @test richness_of(node) == richness(get_clade(assemblage, tree, node))
    end
    @test clade_richness(assemblage, tree, "X") == richness_of("X")
    # species of the clade missing from the assemblage are left out
    part = view(assemblage; species=string.('a':'f'))
    @test clade_richness(part, tree, "root") == richness(get_clade(assemblage, tree, "X"))
end

@testset "nodesites" begin
    assemblage, tree = toy_data()
    sites = sitenames(assemblage)
    for node in ["root", "X", "Y", "Node 3", "a"]
        occupied = richness(get_clade(assemblage, tree, node)) .> 0
        @test nodesites(assemblage, tree, node) == sites[occupied]
        @test nodesites(assemblage, tree, node) ==
            sites[findall(>(0), clade_richness(assemblage, tree, node))]
    end
    @test nodesites(assemblage, tree, "root") == ["s$i" for i in 1:29]  # site 30 is empty
    @test nodesites(assemblage, tree, "a") ==
        sites[findall(>(0), occurrences(assemblage)[1, :])]
    @test nodesites(assemblage, tree, "a") isa Vector{String}
end

@testset "prune_to_shared!" begin
    assemblage, _ = toy_data()
    tree = parsenewick("(" * chop(TOY_NEWICK) * ":1,m:1)top;")
    @test "m" in getleafnames(tree)
    @test prune_to_shared!(tree, assemblage) === tree
    @test sort(getleafnames(tree)) == string.('a':'l')
end

@testset "match_species!" begin
    full, _ = toy_data()
    addtraits!(full, collect(1:12), :number)
    # tips z and m have no data, and species a is not in the tree
    tree = parsenewick("(" * chop(replace(TOY_NEWICK, "a:1" => "z:1")) * ":1,m:1)top;")
    part = view(full; species=string.('l':-1:'a'))
    matched = match_species!(tree, part)
    @test matched[1] === tree
    asm = matched[2]
    tips = getleafnames(tree, preorder)
    @test sort(tips) == string.('b':'l')
    @test tips != sort(tips)  # so the order below is the tree's, not the assemblage's
    @test asm isa Assemblage
    @test speciesnames(asm) == tips
    # occurrences and traits follow their species, and every site is kept
    rows = indexin(tips, speciesnames(full))
    @test occurrences(asm) == occurrences(full)[rows, :]
    @test asm[:number] == rows
    @test sitenames(asm) == sitenames(full)
    # the input is unchanged
    @test speciesnames(part) == string.('l':-1:'a')

    # match_species changes neither input, and matches as match_species! does
    original = parsenewick("(" * chop(replace(TOY_NEWICK, "a:1" => "z:1")) * ":1,m:1)top;")
    leaves = getleafnames(original, preorder)
    newtree, newasm = match_species(original, part)
    @test newtree !== original
    @test getleafnames(original, preorder) == leaves
    @test getleafnames(newtree, preorder) == tips
    @test speciesnames(newasm) == tips
    @test occurrences(newasm) == occurrences(asm)
    @test speciesnames(part) == string.('l':-1:'a')

    # the order of the species does not affect the analysis
    assemblage, tree = toy_data()
    before = node_metrics(assemblage, tree; nsims=30, rng=Xoshiro(11))
    tree, reordered = match_species!(tree, assemblage)
    @test speciesnames(reordered) != speciesnames(assemblage)
    after = node_metrics(reordered, tree; nsims=30, rng=Xoshiro(11))
    @test after.nodes == before.nodes
    for field in (:gnd, :rms, :sd, :varying, :sos)
        @test isequal(getfield(after, field), getfield(before, field))
    end
end

@testset "reproducible with an rng" begin
    assemblage, tree = toy_data()
    a = node_metrics(assemblage, tree; nsims=30, rng=Xoshiro(11))
    b = node_metrics(assemblage, tree; nsims=30, rng=Xoshiro(11))
    c = node_metrics(assemblage, tree; nsims=30, rng=Xoshiro(12))
    for field in (:gnd, :rms, :sd, :varying, :sos)
        @test isequal(getfield(a, field), getfield(b, field))
    end
    @test !isequal(a.sos, c.sos)
    # node_analysis draws the same null for the same rng
    ana = node_analysis(assemblage, tree; nsims=30, rng=Xoshiro(11))
    @test isequal(ana.sos, a.sos)
    @test isequal(ana.gnd, a.gnd)

    clade = get_clade(assemblage, tree, "root")
    sims(seed) = simulate_descendants(clade, tree, "X"; nsims=10, rng=Xoshiro(seed))
    @test sims(3) == sims(3)
    @test sims(3) != sims(4)
    s1, g1 = process_node(assemblage, tree, "root"; nsims=10, rng=Xoshiro(5))
    s2, g2 = process_node(assemblage, tree, "root"; nsims=10, rng=Xoshiro(5))
    @test isequal(s1, s2) && g1 == g2
end

# Empty cells cannot take part in a swap, so they must not slow the null model down: a
# clade spread thinly over a large grid should mix as well as on its own cells.
@testset "the null model mixes on a sparse grid" begin
    for (assemblage, tree) in (toy_data(), sparse_toy_data())
        clade = get_clade(assemblage, tree, "root")
        sims = simulate_descendants(clade, tree, "X"; nsims=100, rng=Xoshiro(7))
        occupied = richness(clade) .> 0
        draws = sims[2:end, occupied]
        repeats = count(i -> view(draws, i, :) == view(draws, i - 1, :), 2:size(draws, 1))
        @test repeats <= 5  # successive draws differ
        # every occupied cell except the one holding all species varies under the null
        @test count(c -> length(unique(c)) > 1, eachcol(draws)) == count(occupied) - 1
    end
end
