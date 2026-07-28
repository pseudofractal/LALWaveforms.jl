using LALWaveforms
using Documenter

DocMeta.setdocmeta!(LALWaveforms, :DocTestSetup, :(using LALWaveforms); recursive = true)

makedocs(
    modules = [LALWaveforms],
    authors = "pseudofractal",
    sitename = "LALWaveforms.jl",
    checkdocs = :exports,
    format = Documenter.HTML(
        canonical = "https://pseudofractal.github.io/LALWaveforms.jl",
        edit_link = "main",
        size_threshold_warn = 200_000,
        size_threshold = 300_000,
    ),
    pages = ["Home" => "index.md"],
)

deploydocs(repo = "github.com/pseudofractal/LALWaveforms.jl.git", devbranch = "main")
