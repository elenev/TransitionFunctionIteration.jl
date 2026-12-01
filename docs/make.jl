using Documenter
using TransitionFunctionIteration
using OutputVault, Parquet2   # loads the saving extension

ENV["GKSwstype"] = "100"   # headless GR for the plots of the @example blocks

makedocs(
    sitename = "TransitionFunctionIteration.jl",
    modules = [TransitionFunctionIteration,
               Base.get_extension(TransitionFunctionIteration, :TransitionFunctionIterationOutputVaultExt)],
    checkdocs = :public,
    pages = [
        "Home" => "index.md",
        "Guide" => [
            "guide/quickstart.md",
            "guide/model.md",
            "guide/simulation.md",
            "guide/moments.md",
            "guide/outputvault.md",
        ],
        "API Reference" => ["api.md", "saving_api.md"],
    ]
)

# Host docs on GitHub Pages
deploydocs(
    repo = "github.com/elenev/TransitionFunctionIteration.jl.git",
)