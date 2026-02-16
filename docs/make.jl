using Hyperion
using Documenter

DocMeta.setdocmeta!(Hyperion, :DocTestSetup, :(using Hyperion); recursive=true)

makedocs(;
    modules=[Hyperion],
    authors="MultiSimOLAB",
    sitename="Hyperion.jl",
    format=Documenter.HTML(;
        canonical="https://jmartfrut.github.io/Hyperion.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
    ],
)

deploydocs(;
    repo="github.com/jmartfrut/Hyperion.jl",
    devbranch="main",
)
