using IgSNPer
using Documenter

DocMeta.setdocmeta!(IgSNPer, :DocTestSetup, :(using IgSNPer); recursive=true)

makedocs(;
    modules=[IgSNPer],
    remotes=nothing,
    authors="Mateusz Kaduk <mateusz.kaduk@gmail.com> and contributors",
    sitename="IgSNPer.jl",
    format=Documenter.HTML(;
        canonical="https://gkhlab.gitlab.io/IgSNPer.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
    ],
)
