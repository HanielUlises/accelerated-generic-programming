# finite-model-theory

Two correspondences between partition refinement and logic on finite structures, as header-only
C++23 with OpenMP.

- `include/fmth/refine.hpp`: parallel refinement in rounds. Counting neighbours gives colour
  refinement (1-WL, two-variable logic with counting). Not counting them gives bisimilarity (modal
  logic). Hashes are used for speed, and the final partition is checked exactly. A sequential
  worklist algorithm is included for comparison.
- `include/fmth/modal.hpp`: modal formulas, a model checker, characteristic formulas and quotients.
- `include/fmth/small.hpp`: all graphs on at most 9 vertices, and the bijective two-pebble game
  solved from its definition.
- `include/fmth/generate.hpp`: input families.

```sh
cmake -B build && cmake --build build -j && ctest --test-dir build --output-on-failure
build/bench_wl rounds     # also: time, small
build/bench_modal depth   # also: check
```

`results/` holds the output used in the essays *Colour Refinement and Two-Variable Logic* and
*Bisimulation and Modal Logic*. The machine (Core i7-10870H, GCC 14.3) was not idle during the
timings. Without OpenMP flags the code does not build, because it includes `omp.h`.
