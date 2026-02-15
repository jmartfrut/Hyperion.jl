using Volta
using Documenter

DocMeta.setdocmeta!(Volta, :DocTestSetup, :(using Volta); recursive=true)

makedocs(;
    modules=[Volta],
    authors="MultiSimOLAB",
    sitename="Volta.jl",
    format=Documenter.HTML(;
        canonical="https://jmartfrut.github.io/Volta.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
    ],
)

deploydocs(;
    repo="github.com/jmartfrut/Volta.jl",
    devbranch="main",
)
