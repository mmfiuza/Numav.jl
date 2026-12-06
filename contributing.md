# Contributing

This is a guide to expose the overall structure of the Numav project. It covers the most important aspects worth knowing if you want to contribute to the development.

## Docker development container

To contribute to Numav, the first step is to use the Docker development container. This ensures a development environment that is consistent across multiple machines. The container is described by `.devcontainer/devcontainer.json`, which follows the open [Dev Container specification](https://containers.dev), and by the other files in that folder. All the ways of starting it below use the same container, so you can, for example, start it in VS Code and also open a shell in it from a terminal. The image also builds on `aarch64` hosts (for example, Apple Silicon), but Intel oneMKL is only available on `x86_64`.

### Via VS Code
Install the Dev Containers extension and open the root folder of this repository. Then, click the remote indicator in the bottom-left corner and select **Reopen in Container**. The first start builds the image, which takes a while.

### Via Linux terminal
To start the container (or open a shell in it, if it is already running) directly in a Linux terminal, go to the root directory of this repository and run:
```
./.devcontainer/start-container.sh <path-to-your-github-ssh-keys>
```
`<path-to-your-github-ssh-keys>` is an optional argument. Its default value is `~/.ssh`. The script starts an SSH agent at `~/.cache/numav/ssh-agent/agent.sock` (if one is not already running there) and adds the keys to it. That directory is shared with the container, so git over SSH works inside it. Its path never changes, so the container keeps working after the host or WSL restarts. Your `~/.gitconfig` is copied into the container.

### Claude Code
[Claude Code](https://claude.com/claude-code) is installed in the container. Run `claude` and log in once: the login and settings are stored in the `numav_claude-config` Docker volume, so they survive container rebuilds.

### Updating the container
The versions of the base image, Eigen, oneMKL, Juliaup and Julia are set at the top of each step in `.devcontainer/Dockerfile`, together with the SHA-256 checksum of each download. To update a download, change both its version (or URL) and its checksum (`curl -fsSL <url> | sha256sum`). After changing the Dockerfile, rebuild with **Dev Containers: Rebuild Container** in VS Code, or `docker compose -f .devcontainer/docker-compose.yml up -d --build`.

## Interaction between Julia and C++

Numav is a Julia library mostly written in C++. The communication between the Julia and C++ parts is done via CxxWrap, which is a pair of two libraries: `libcxxwrap_julia` and `CxxWrap.jl`. The first one is a C++ library that is able to convert elements of C++ libraries to symbols in a shared library that can be accessed through Julia. On the other hand, `CxxWrap.jl` is a Julia library that can read the symbols in a shared library created with `libcxxwrap_julia`. Thus, `libcxxwrap_julia` and `CxxWrap.jl` are libraries from different languages that are able to exchange information. This process makes it possible to map C++ functions to Julia functions and vice versa, making a two-way bind.

Thus, the complete Numav ecosystem is split into four libraries:
- `libnumav`;
- `libnumav_julia`;
- `numav_julia_jll`;
- `Numav.jl`.

### 1: `libnumav`

`libnumav` is a pure C++ library, having the core calculation engine of Numav ecosystem. It is located in the `c++` directory of this repository. It is not recommended to be used as a standalone C++ library. Its API was never intended to be user-friendly or well documented. The only purpose of `libnumav` is to have a tiny amount of functions that can be called from Julia later.

### 2: `libnumav_julia`

`libnumav_julia` is a C++ library that provides the functions of `libnumav` in a way that is accessible from Julia. More specifically, `libcxxwrap_julia` is used with `libnumav`, resulting in `libnumav_julia`.

### 3: `numav_julia_jll`

`numav_julia_jll` is a Julia library that contains `libnumav_julia` compiled as a dynamic library. More specifically, it is considered a [JLL package](https://docs.binarybuilder.org/stable/jll/), registered as an official Julia package downloadable through the package manager ([Pkg](https://docs.julialang.org/en/v1/stdlib/Pkg/)). The main objective of this package is to create an easy way for the Julia users to download a precompiled copy of `libnumav_julia`.

### 4: `Numav.jl`

`Numav.jl` is the top-level Julia library, that the user will manually install. It has `numav_julia_jll` as a dependency that is automatically installed, bringing Numav's C++ component. The API of Numav is meant to be very user-friendly and well documented. It exploits the flexibility of Julia while converting instructions to the C++ component, which is not flexible, but has great performance.

## Building `libnumav`

If needed, `libnumav` can be built as a static or dynamic standalone C++ library by the following commands:

- **Static build**
```
cd c++ &&
rm -rf build &&
cmake . -B build -D CMAKE_BUILD_TYPE=Release \
-D CMAKE_PREFIX_PATH="\
/opt/intel/oneapi/mkl/2025.2/lib/cmake" &&
cmake --build build --parallel $(nproc) &&
cd ..
```

- **Dynamic build**
```
cd c++ &&
rm -rf build &&
cmake . -B build -D CMAKE_BUILD_TYPE=Release \
-D BUILD_SHARED_LIBS=TRUE \
-D CMAKE_PREFIX_PATH="\
/opt/intel/oneapi/mkl/2025.2/lib/cmake" &&
cmake --build build --parallel $(nproc) &&
cd ..
```

## Developing the package locally

In Julia's package manager ([Pkg](https://docs.julialang.org/en/v1/stdlib/Pkg/)), `dev` (short for `develop`) tells Julia to use a package directly from a folder on your machine, instead of using the registered version that Pkg downloads and stores as a read-only copy. For example, `dev some_path` in the Pkg mode of the Julia REPL makes your current environment load the package found in `some_path`. Thus, any edit you make to the source code is used the next time the package is loaded, without having to reinstall anything. Also, `dev` can be reverted with the command `free`, like `dev some_package`.

`Numav.jl` is meant to be developed inside the Docker development container described above. What you need to set up for local development depends on what you intend to change:

- **Option 1 (for Julia part only):** you only need to `dev` `Numav.jl` itself. The C++ component is taken from the precompiled `numav_julia_jll` that is already registered, so nothing has to be compiled.
- **Option 2 (for C++ part):** you need to build your own local copy of `numav_julia_jll` and `libnumav_julia`, and make `Numav.jl` use them instead of the registered ones.

### Versions of `numav_julia_jll` and `Numav.jl`

`numav_julia_jll` and `Numav.jl` are two different packages, and **they have different version numbers**. `Numav.jl` follows the versioning of the Julia API that users interact with, while `numav_julia_jll` follows the versioning of the compiled binaries. A new version of one of them does not imply a new version of the other: a change that only touches the Julia code does not require a new JLL, and a change in the C++ code requires a new JLL and a matching update of the version required by `Numav.jl`.

### Yggdrasil and the JLL recipe

`numav_julia_jll` cannot be built by hand. It has to be built by its recipe in [Yggdrasil](https://github.com/JuliaPackaging/Yggdrasil), the community repository of build recipes for JLL packages. The recipe of Numav is the file `N/numav_julia/build_tarballs.jl` of [Yggdrasil](https://github.com/JuliaPackaging/Yggdrasil).

For that reason, if you plan to change the C++ part, it is **highly recommended to clone Yggdrasil to the root of this repository**:
```
git clone https://github.com/JuliaPackaging/Yggdrasil.git
```
The commands in this guide assume that the recipe is located at `Yggdrasil/N/numav_julia/build_tarballs.jl` relative to the root of the repository (that is, `/workspace/Yggdrasil/...` inside the container). Yggdrasil is not part of Numav, so do not commit it to this repository.

### Option 1: changing only the Julia part

Open Julia in the root of the repository and, in the package manager (press `]` in the REPL), run:
```
dev /workspace
```
This replaces the registered version of `Numav.jl` by the local copy, so every change you make to the Julia code is used directly.

### Option 2: changing the C++ part too

Follow these steps in order.

**1. Build the JLL for local testing.** From the root of the repository, run the recipe in Yggdrasil with the `--deploy-jll=local` option:
```
rm -rf build && rm -rf install && rm -rf products &&
JULIA_TARGET=$(julia +release -e \
'print("$(VERSION.major).$(VERSION.minor).0")') &&
julia +1.12.4 \
/workspace/Yggdrasil/N/numav_julia/build_tarballs.jl \
--deploy-jll=local x86_64-linux-gnu-julia_version+$JULIA_TARGET
```
This builds `numav_julia_jll` and deploys it locally, without registering or publishing anything. The package is placed in `/usr/local/share/julia/dev/numav_julia_jll`.

**2. Dev the Julia packages.** In the package manager, `dev` both the local JLL and `Numav.jl`.
```
dev /usr/local/share/julia/dev/numav_julia_jll
dev /workspace
```

**3. Generate the override for `numav_julia_jll`.** The override makes the JLL load the `libnumav_julia` library that you compile locally, instead of the precompiled one:
```
julia c++/generate_override.jl
```

**4. Build `libnumav_julia` for local testing.** This compiles the C++ code with the Julia bindings and installs it into the override directory:
```
rm -rf build &&
rm -rf c++/override/lib &&
JLCXX_PREFIX=$(julia -e '
numav = Base.identify_package("Numav")
cxxwrap = Base.identify_package(numav, "CxxWrap")
CxxWrap = Base.require(cxxwrap)
print(CxxWrap.prefix_path())') &&
cmake c++ -B build \
-D CMAKE_BUILD_TYPE=Release \
-D SOLVER=ONEMKL \
-D BIND_JULIA=TRUE \
-D CMAKE_INSTALL_PREFIX=c++/override \
-D CMAKE_PREFIX_PATH="\
/opt/intel/oneapi/mkl/2025.2/lib/cmake;\
$JLCXX_PREFIX" &&
cmake --build build --parallel $(nproc) &&
cmake --install ./build
```
The second entry of `CMAKE_PREFIX_PATH` is the directory of `libcxxwrap_julia`, which contains the `JlCxx` CMake package. It is a Julia artifact, so its path may change between versions of Julia or of the library. For this reason, it is obtained with [`CxxWrap.prefix_path()`](https://github.com/JuliaInterop/CxxWrap.jl#compiling-the-c-code).

From now on, whenever you change the C++ code, repeat step 4 to rebuild and reinstall `libnumav_julia`. Steps 1 to 3 only need to be repeated if the recipe or the JLL itself changes, or if the `release` channel moves to a new minor version of Julia.

## Conventions

### Naming arrays
An array is named after the index it takes and the value it holds, as `<from>_to_<to>`, using the acronyms of the [glossary](#glossary). For example, `vei_to_ivr[vei]` is the internal volume region of the volume element `vei`, and `fi_to_freq[fi]` is the frequency of the frequency index `fi`. The number of items of an index is `<index>_count` (`vei_count`, `fi_count`).

**2-D arrays.** When an array takes two indices, both go in the name, as `<row>_<col>_to_<to>`. For example, `pvi_fi_to_pressure` holds the pressure of each pressure value index `pvi` at each frequency index `fi`, `di_ni_to_xyz` holds each coordinate of each node, and `eniv_vei_to_ni` holds each node of each volume element. The indices are listed in the order they are written in Julia, so the first one is the row:
- In Julia, it is a `Matrix` indexed as `s._pvi_fi_to_pressure[pvi, fi]`. Julia matrices are column-major, so the row index is contiguous in memory.
- It is passed to C++ with `vec`, as a flat array with the same layout. In C++, index it with the row term first, then the column term multiplied by the row count, in the same order as the name: `_pvi_fi_to_pressure[pvi + fi*_pvi_count]`.

**Nested arrays in C++.** Inside `libnumav`, an array of arrays is indexed outer index first, as `a[outer][inner]`, so it is named `<outer>_to_<inner>_to_<to>`, in the same order. For example, the parameter `di_ni_to_xyz` is stored as `_ni_to_di_to_xyz`, an array of `std::array`, and read as `_ni_to_di_to_xyz[ni][di]`. The same holds for jagged arrays, such as `_ivr_to_mnzi_to_stif_fip[ivr][mnzi]`, and for arrays of maps, such as `isrv_to_ni_to_mnzi[isrv].at(ni)`.

### Glossary
Words and acronyms used in names. Acronyms ending in `i` are usually indices: integers that identify one item, counted from 1 in Julia and from 0 in C++.

- `idx`: an index, when no specific acronym fits.
- `fi` (frequency index): the index of one simulated frequency.
- `di` (dimension index): index of x, y or z.
- `fdpq` (frequency-dependent physical quantity): density, speed of sound, impedance, velocity, volume velocity, pressure or others. Given as a constant, a function or a table of frequency (see `docs/src/fdpq.md`).
- `fdpqv` (frequency-dependent physical quantity value): the value of an `fdpq` at one frequency.
- (external region): a number from a mesh file (`.bdf`) or from the API that puts an entity in a group, usually a material. External means that the number comes from an external source, such as a mesh file. It is not necessarily consecutive, since mesh formats have arbitrary conventions.
    - `esr`: external surface region.
    - `evr`: external volume region.
- (internal region): Numav's own number for a region, hence internal. It is always consecutive from 0 (from 1 in Julia), which is convenient in C++.
    - `ivr`: internal volume region.
    - `isr`: internal surface region.
        - `isri`: for known specific acoustic impedance.
        - `isrv`: for known normal velocity.
        - `isrp`: for known pressure.
- `ni` (node index): index of a node of the mesh.
- `vei` (volume element index): index of a volume element.
- `sei` (surface element index): index of a surface element.
    - `seii`: for known specific acoustic impedance.
    - `seiv`: for known normal velocity.
    - `seip`: for known pressure.
- `eni` (elemental node index): the position of a node inside its element (local numbering).
    - `enis`: for surface elements (3 or 6 nodes).
    - `eniv`: for volume elements (4 or 10 nodes).
- `vtx` (vertex): a corner node of an element. Quadratic elements also have non-vertex nodes, in the middle of each edge.
- `nci` (node combination index): index of each pair of nodes of an element.
- `gpi` (gauss point index): index of a point of a Gauss quadrature.
- `cni` (cut node index): index of a point where a plane cuts an edge of the mesh.
- `vpi` (velocity point index): index of a point source of volume velocity.
- `ppi` (pressure point index): index of a point with a prescribed pressure.
- `pvi` (pressure value index): index of a group of nodes that belong to the same pressure regions and points, so they get the same pressure value (the average of those sources).
- `pni` (pressure node index): index of a node with a prescribed pressure. For a given pvi, each of the nodes of that pvi will have its corresponding pni.
- `a`, `b` and `x`: terms of the system Ax=b.
- `nzi` (non-zero index): index of each non-zero entries of a sparse matrix.
- `fdp` (frequency dependent part): refers to a computed part that changes with frequency.
- `fip` (frequency independent part): refers to a computed part that does not change with frequency.
- `mnzi` (material non-zero index): index of each non-zero term that a given material adds to an entry of `a` or `b`. Each material contributes to only some specific terms of `a` or `b`. Thus, each material has its own `mnzi` numbering, indexing all these contributions.

### Line length
Each line of code must not pass 80 characters. This applies to every source file of the project: Julia, C++, CMake, shell scripts, the Dockerfile and configuration files such as GitHub workflows. Break long lines inside parentheses, brackets or braces, or with the line continuation of the language (`\` in shell scripts and in the Dockerfile). Long URLs and checksums can be split into variables or continued on the next line.

The only exceptions are:
- third-party code, in `c++/third-party/`, which is kept as it was obtained;
- lines that cannot be split, such as a long path inside a JSON string (for example, in `.vscode/c_cpp_properties.json`);
- the `FROM` line of `.devcontainer/Dockerfile`, because the Dev Containers extension parses it on its own and fails on a `\` continuation;
- Markdown files, where each paragraph is written in a single line, and raw HTML blocks in the documentation. Code examples in Markdown files should still follow the limit.

To find the lines that pass the limit in a file, run:
```
awk 'length($0) > 80 {print FILENAME ":" FNR}' <file>
```

## Documentation

The documentation is built with the following command:
```
julia --project=docs docs/make.jl
```

To preview it locally, run:
```
julia docs/preview.jl
```
and open http://localhost:8000/ in you browser.

## Testing

In the `test` directory, Numav has a test suite. It is meant to ensure that every functionality works as intended, providing accurate results.

To run the tests, type in the Pkg mode of the Julia REPL (press `]`):
```julia
test Numav
```
This will test the instance of Numav that is currently loaded by Pkg, whether it is a `dev` copy or the registered version.

New features and bug fixes should come with tests.

The tests are split into one file per area, all included by `test/runtests.jl`:
- `simulation.jl`, `frequency.jl`, `mesh.jl`, `materials.jl` and `sources.jl` test the functions that set up a simulation, in the order they are usually called;
- `run.jl` tests what `run!` requires and complete workflows with every kind of input;
- `output.jl` tests the structure of the HDF5 file written by `run!`;
- `physics.jl` tests properties that any correct solution has (imposed pressures, linearity, superposition, reciprocity and low-frequency limits), without reference data;
- `accuracy.jl` compares results with the reference data in `test/p-expected-*.txt`;
- `utils.jl` tests internal helper functions.

Shared constants (such as facts about the test mesh `test/test1.bdf`) and helper functions are in `test/helpers.jl`. Results are written to a temporary directory, not to `test/`. Known problems that are not fixed yet are marked with `@test_broken`: when one is fixed, the test suite reports an unexpected pass, and `@test_broken` must be changed to `@test`.

## Change log

The change log is the file `CHANGELOG.md` in the root of the repository. It follows the [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) format, and it is the source of the **Release notes** page of the documentation. That page is generated by [Changelog.jl](https://github.com/JuliaDocs/Changelog.jl) in `docs/make.jl`, so never edit `docs/src/release-notes.md` directly.

Every change that users can notice must add a line under `## Unreleased` in `CHANGELOG.md`, inside the right subsection (`### Added`, `### Changed`, `### Deprecated`, `### Removed` or `### Fixed`). Start breaking changes with `**Breaking:**`. To link a pull request or an issue, write its number as `[#12]`. Changelog.jl turns it into a link when the documentation is built. Internal changes, such as refactoring without noticeable difference in use, can be omitted from users. Mentions to the name `numav_julia_jll` are discouraged, since the users may not be aware of what this package is.

## Releasing new versions

`Numav.jl` and `numav_julia_jll` have different version numbers and are released separately, each through its own process. If a change touches the C++ part, release the JLL first, because `Numav.jl` needs to depend on the new JLL version.

### Releasing `Numav.jl`

1. Update the `version` field in the `Project.toml` of `Numav.jl`. If the release depends on a new version of `numav_julia_jll`, also update its entry in the `[compat]` section. Remember that a breaking change requires a new `MINOR` version while Numav is `0.y.z` (see the Versioning section of `CHANGELOG.md`).
2. In `CHANGELOG.md`, rename `## Unreleased` to `## [vX.Y.Z] - YYYY-MM-DD` with the new version and today's date, and add a new empty `## Unreleased` section above it.
3. Make sure the commit you want to release is merged into `main`.
4. On that commit in GitHub, write the following comment, pasting the section of the new version from `CHANGELOG.md` below `Release notes:`:
```
@JuliaRegistrator register branch=main

Release notes:

<section of the new version from CHANGELOG.md>
```
The release notes are added to the registry pull request and to the GitHub release created by TagBot. The General registry requires them for breaking releases.

The comment will trigger [@JuliaRegistrator](https://github.com/JuliaRegistrator) to open a pull request to the Julia General registry with the new version. Once it is merged, the new version becomes available to users through the package manager. In this process the documentation of the new version will be automatically built and deployed to the GitGub Pages. Also, a new release and tag will be created automatically on Numav's repository.

### Releasing `numav_julia_jll`

`numav_julia_jll` is built and registered from its recipe in [Yggdrasil](https://github.com/JuliaPackaging/Yggdrasil), so a new version is released by opening a pull request to that repository:

1. Edit the recipe at `N/numav_julia/build_tarballs.jl`. Update the `version` to the new JLL version, and update the source code URL so that it points to the code you want to build.
2. Open a pull request with the changes to Yggdrasil.
3. When the pull request is merged, Yggdrasil's automated build process builds the binaries for all supported platforms and registers the new `numav_julia_jll` version in the General registry.

Remember that the version number of the JLL is independent of the version number of `Numav.jl`, so do not try to keep them equal.

## To do

- Add checks to improve the robustness of the `.bdf` reader. Check for poorly formatted files or impossible mesh configurations.
- Create a function called `plot_pressure`. It should show the SPL curve along frequency at some chosen point.
- Create two functions: `plot_surface_regions` and `plot_volume_regions`. They should show the mesh indicating visually all the regions, grouping by color or any other visual manner. The number of each region must be clear.
- Make point volume velocity sound sources be split into all 4 closest points. Currently, Numav only applies the source to the closest node, like if the source was exactly on it.
- Check if points given by the users are outside the simulation domain.
