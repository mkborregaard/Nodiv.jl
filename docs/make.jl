using Documenter
using Nodiv

# GR needs to be told there is no display, or plotting fails on a CI runner
get!(ENV, "GKSwstype", "100")

makedocs(;
    modules=[Nodiv],
    sitename="Nodiv.jl",
    authors="Michael Krabbe Borregaard",
    pages=[
        "Home" => "index.md",
        "Installation" => "install.md",
        "Tutorial / Quick start" => "tutorial.md",
        "Manual" => Any[
            "The method" => "man/method.md",
            "Preparing the data" => "man/data.md",
            "Running the analysis" => "man/analysis.md",
            "Divergence scores" => "man/scores.md",
            "Working with the results" => "man/results.md",
            "Grouping nodes by SOS pattern" => "man/grouping.md",
            "Plotting" => "man/plotting.md",
        ],
        "Coming from the R package nodiv" => "rnodiv.md",
        "List of functions" => "functionlist.md",
    ],
)

deploydocs(; repo="github.com/mkborregaard/Nodiv.jl.git", push_preview=true)
