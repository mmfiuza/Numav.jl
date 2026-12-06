# CLAUDE.md

Numav.jl is a Julia library for acoustic simulations (FEM, Helmholtz equation). The user-facing API is Julia; the number crunching is C++ called through CxxWrap. Read `contributing.md` for the full developer guide, including the naming glossary — it is authoritative.

## Architecture

Four layers, bottom to top:

1. `libnumav` — pure C++20 engine in `c++/` (`c++/src/modules/fem-helmholtz/`, public header `c++/include/numav/numav.hpp`). Not meant as a standalone library.
2. `libnumav_julia` — CxxWrap bindings in `c++/numav_julia.cpp` (built with `-D BIND_JULIA=TRUE`).
3. `numav_julia_jll` — the precompiled `libnumav_julia`, built **only** from the Yggdrasil recipe `N/numav_julia/build_tarballs.jl`. Never build or publish it by hand.
4. `Numav.jl` — the Julia package in `src/`. `src/cpp.jl` loads the JLL via `@wrapmodule`.

Julia side layout: `src/Numav.jl` only `include`s files; generic pieces live in `src/*.jl`, method-specific ones in `src/fem-helmholtz/`.

## Conventions

- **Naming follows the glossary in `contributing.md`.** Arrays are named `<from>_to_<to>` (e.g. `vei_to_ivr`), 2-D arrays `<row>_<col>_to_<to>` in Julia index order (e.g. `pvi_fi_to_pressure` is `m[pvi, fi]` in Julia and `[pvi + fi*pvi_count]` in C++; `eniv_vei_to_ni`), C++ arrays of arrays `<outer>_to_<inner>_to_<to>` (`_vei_to_eniv_to_ni[vei][eniv]`), counts `<thing>_count`. See "Naming arrays" there. Distinguish *external* regions (`esr`/`evr`, arbitrary numbers from mesh files) from *internal* regions (`isr*`/`ivr`, always consecutive from 0). Mappings between them are `Bijection`s (`_esr_isri_bimap`, ...).
- Internal Julia functions and struct fields start with `_`; public API functions are `export`ed at the top of the file that defines them. Mutating functions end with `!`.
- **Docstrings are not written inline.** Each public function's docs live in `src/docs/<function_name>.md` and are attached by `ExternalDocstrings.@define_docstrings`. A new public function needs a matching `.md` there (and usually an entry in `docs/src/`).
- Every source file starts with the copyright header line used by the existing files.
- Lines of code must not pass 80 characters (see "Conventions" in `contributing.md` for the exceptions).
- Physical inputs use SI units; frequency-dependent quantities are `Fdpq` (see `docs/src/fdpq.md`).

## Versions

`Numav.jl` (`Project.toml` `version`) and `numav_julia_jll` (pinned exactly in `[compat]`) are versioned **independently**. Julia-only changes need no new JLL. A C++ change needs a new JLL released through Yggdrasil first, then a `[compat]` bump here. Do not try to keep the numbers equal.

## Commands

Development happens in the Docker dev container (everything in `.devcontainer/`); paths below assume the repo is at `/workspace`.

- Tests: `julia --project -e 'using Pkg; Pkg.test()'` (runs `test/runtests.jl`, which includes one file per area: `simulation.jl`, `frequency.jl`, `mesh.jl`, `materials.jl`, `sources.jl`, `run.jl`, `output.jl`, `physics.jl`, `accuracy.jl`, `utils.jl`; shared helpers are in `test/helpers.jl`). GLMakie is a dependency, so headless runs may need `xvfb-run`.
- Docs: `julia --project=docs docs/make.jl`; preview with `julia docs/preview.jl` (http://localhost:8000).
- Julia-only work: `dev /workspace` in Pkg mode, so the registered JLL is used.
- C++ work: follow "Option 2" in `contributing.md` (local JLL via Yggdrasil, `c++/generate_override.jl`, then rebuild `libnumav_julia` with CMake into `c++/override`). After changing C++, repeat only step 4.
- CMake solver backend: `-D SOLVER=ONEMKL` (default; MKL at `/opt/intel/oneapi/mkl/2025.2`, x86_64 only), `INTERNAL`, `EIGEN` or `MUMPS`.

## Gotchas

- `Yggdrasil/`, `build/`, `products/`, `*.h5`, `*.bdf` (except under `test/`) and `Manifest.toml` are gitignored — never commit them.
- Test fixtures (`test/test1.bdf`, `test/*.txt`) are reference data for accuracy checks; do not regenerate them casually.
- New features and bug fixes should come with tests in `test/`.
- User-visible changes need an entry under `## Unreleased` in `CHANGELOG.md` (Keep a Changelog style, `**Breaking:**` prefix when needed, no `numav_julia_jll` versions). `docs/src/release-notes.md` is generated from it by Changelog.jl in `docs/make.jl` — never edit it.
- Releases: `Numav.jl` is registered by commenting `@JuliaRegistrator register branch=main` on a commit on `main` — only the maintainer does this.
- The open to-do list is at the end of `contributing.md`.
