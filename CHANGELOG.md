# Release notes

All notable changes to Numav.jl are listed in this file. The project follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html) as interpreted by Julia's package manager.

## Versioning

A version number has the form `MAJOR.MINOR.PATCH`. Julia's package manager ([Pkg](https://pkgdocs.julialang.org/v1/compatibility/)) treats the **leftmost non-zero number** as the one that signals breaking changes:

- `1.y.z` and above: only a change of `MAJOR` is breaking. `1.2.0 → 1.3.0` adds features, and `1.2.0 → 1.2.1` fixes bugs.
- `0.y.z`: `MINOR` works like `MAJOR`. `0.3.2 → 0.4.0` may break your code, while `0.4.0 → 0.4.1` cannot.
- `0.0.z`: every change of `PATCH` may be breaking.

## Unreleased


### Added

- This page of release notes.
- `theme` keyword argument of `plot_pressure_field`, to choose a light or dark plot (`Light`, `Dark`), or follow the operating system's setting (`Automatic`).
- `quantity` keyword argument of `plot_pressure_field`, to plot the magnitude, RMS value, sound pressure level, real part, imaginary part or phase of the sound pressure (`Magnitude`, `RMS`, `SPL`, `RealPart`, `ImaginaryPart`, `Phase`).
- `Logarithmic` option of the `sampling_density` keyword argument of `set_frequency!`, to space frequencies evenly on a logarithmic scale.

### Changed

- **Breaking:** the `db` keyword argument of `plot_pressure_field` was removed. Use `quantity=SPL` instead of `db=true`.
- `plot_pressure_field` now follows the operating system's dark mode setting by default. Pass `theme=Light` for the previous look.

### Fixed

- `set_frequency!` now throws an `ArgumentError` for frequencies that make no physical sense: an empty `vector`, negative or non-finite frequencies, `min` greater than `max`, `length` smaller than 2 and a `step` that is not positive. Before, most of them were accepted, and `length` smaller than 2 threw an `AssertionError`.
- `add_sound_source!` now throws an `ArgumentError` when `coordinates` has a `NaN` or infinite component. Before, the source was assigned to an invalid node.
- `run!` no longer crashes Julia when a density, speed of sound or specific acoustic impedance is zero (or not finite) at a simulated frequency. It now throws an `ArgumentError` that names the quantity, the region and the frequency, before anything is computed or written.
- `add_volume_material!`, `add_surface_material!` and `add_sound_source!` no longer leave a simulation partly changed when given a list of regions or points with an invalid item. They now check every item first, and add nothing if any of them is invalid. A region repeated in the list now throws an `ArgumentError`.
- The error of `run!` when the frequency is not defined now points to `set_frequency!` instead of `set_maximum_frequency!`, which does not exist.

## [v0.4.0] - 2026-11-27

### Changed

- **Breaking:** the term *physical group* was renamed to *region*. The keyword argument `physical_group` of `add_sound_source!`, `add_surface_material!` and `add_volume_material!` is now `region`.

### Added

- Units in the example codes.

## [v0.3.2] - 2026-11-16

### Added

- `examples/example1.jl`, the example used in the documentation.

### Changed

- Improved documentation and contributing guide.

## [v0.3.1] - 2026-09-17

### Fixed

- Frequency-dependent physical quantities no longer crash on Windows.

## [v0.3.0] - 2026-09-03

### Changed

- **Breaking:** result files no longer store all the simulation inputs, and they are now written from Julia.
- Meshes (`.bdf`) are now read in Julia instead of C++.
- Each simulation runs as a single call to the C++ engine.
- Functions with no meaningful return value now return `nothing`.

### Fixed

- Pressure boundary conditions were applied incorrectly, also when multiple pressures were defined for a single node.
- Phase inversion for particle velocity or volume velocity sources.
- Several typos and logic mistakes in error messages.

## [v0.2.4] - 2026-07-30

### Added

- `plot_pressure_field`, with a colormap option and up to three planes at once.
- `get_frequency_vector`.

### Changed

- Wider compat bounds for dependencies, including CxxWrap.

## [v0.2.3] - 2026-07-23

### Fixed

- Automatic deployment of the documentation.

## [v0.2.2] - 2026-07-22

### Fixed

- Automatic building of the documentation.

## [v0.2.1] - 2026-07-22

### Added

- Documentation built with Documenter.jl.

## [v0.2.0] - 2026-07-13

### Changed

- **Breaking:** the simulation type is chosen by passing singletons instead of symbols or types, and it is created with `create_simulation`.
- **Breaking:** mutating functions end with `!`, and `simulate` was renamed to `run!`.
- **Breaking:** the argument `impedance` was renamed to `specific_acoustic_impedance`.
- **Breaking:** the order of the parameters of `set_frequency!` changed, and a `step` parameter was added.
- `physical_group` and `coordinates` accept vectors.
- Public functions accept more general integer types.

### Added

- Quadratic-order simulations.
- Information about materials and sound sources in the exported HDF5 file.
- Check that the result export path is defined before the simulation runs.

### Fixed

- A missing absolute value in the calculation of the Jacobian determinant.

## [v0.1.0] - 2026-06-08

First registered version.
