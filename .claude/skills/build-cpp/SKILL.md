---
name: build-cpp
description: Rebuild libnumav_julia from the C++ sources into c++/override so the local Numav.jl uses it. Use after editing anything under c++/.
---

This is step 4 of "Option 2" in `contributing.md`. It assumes steps 1–3 are done: the local `numav_julia_jll` was built from Yggdrasil, both packages are `dev`ed, and `julia c++/generate_override.jl` was run. If `c++/override` or the dev'd JLL at `/usr/local/share/julia/dev/numav_julia_jll` is missing, tell the user to do steps 1–3 first. Don't attempt them yourself unless asked.

From the repository root:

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

- If the C++ API seen by Julia changed (signatures in `c++/numav_julia.cpp`), restart Julia before testing: CxxWrap bindings are fixed at load time.
- After a successful build, run the `test` skill.
- A C++ change shipped to users requires a new `numav_julia_jll` release via Yggdrasil, then a `[compat]` bump in `Project.toml` (see "Releasing" in `contributing.md`). Point this out, but don't do it unless asked.
