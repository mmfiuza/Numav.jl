# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

import Changelog
import Documenter
import Markdown
using Numav

function parse_md_file(filename)
    return Markdown.parse(read(joinpath(@__DIR__, "src", filename), String))
end

# Generate the release notes page from CHANGELOG.md
Changelog.generate(
    Changelog.Documenter(),
    joinpath(@__DIR__, "..", "CHANGELOG.md"),
    joinpath(@__DIR__, "src", "release-notes.md");
    repo = "mmfiuza/Numav.jl",
)

Documenter.makedocs(
    sitename="Numav.jl",
    # modules = [Numav], # error if some docstring is forgotten to be showed
    meta = Dict(:CollapsedDocStrings => true),
    format = Documenter.HTML(
        assets = ["assets/custom.css"],
        prettyurls = false,
        canonical = "https://mmfiuza.github.io/Numav.jl",
    ),
    pages = [
        "Home" => "index.md",
        "Components" => [
            "FEM" => [
                "Helmholtz" => "fem-helmholtz.md",
            ],
        ],
        "Conventions" => "conventions.md",
        "Frequency-dependent physical quantities" => "fdpq.md",
        "Complex amplitudes" => "cmplx-amp.md",
        "Release notes" => "release-notes.md",
        "Credits" => "credits.md",
        "License" => "license.md",
    ],
)

Documenter.deploydocs(
    repo = "github.com/mmfiuza/Numav.jl.git",
    devbranch = "main",
)
