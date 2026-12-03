---
name: test
description: Run the Numav.jl test suite and report failures. Use after changing Julia or C++ code, or when asked to run the tests.
---

Run the Numav.jl test suite from the repository root:

```
julia --project -e 'using Pkg; Pkg.test()'
```

- This tests whichever Numav (and `numav_julia_jll`) the environment currently resolves: a `dev` copy or the registered version. If C++ was changed, make sure `libnumav_julia` was rebuilt first (step 4 of "Option 2" in `contributing.md`), otherwise the old binary is tested.
- GLMakie is a dependency. If loading fails for lack of a display, rerun under `xvfb-run -s '-screen 0 1024x768x24'`.
- `test/runtests.jl` silences logging and the progress bar, so a failure shows only through the `@test` output. To debug one, run the failing file with logging on.
- Report the pass/fail counts and, for each failure, the test file, the expression and the evaluated values. Do not edit the reference data in `test/*.txt` or `test/test1.bdf` to make a test pass.
