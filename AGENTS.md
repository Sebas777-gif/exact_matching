# Agent notes

Exact matching distance (and an interleaving-distance bracket) for
2-parameter persistence modules. `README.md` explains the algorithm; this
file holds the working rules and the pitfalls that are not visible in the
code.

## Ground rules

- Ask before running anything that overwrites results the user keeps
  (see "Benchmarks" below).

## Build

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j 8
cmake -S interleaving -B interleaving/build && cmake --build interleaving/build -j 8
```

- **Check the build type before timing anything**
  (`grep CMAKE_BUILD_TYPE build/CMakeCache.txt`). A Debug `build/` is
  5-10x slower and has invalidated timings before. If `build/` is Debug,
  time with a separate Release build directory rather than reconfiguring
  the user's.
- External dependencies (paths set in `CMakeLists.txt`): CGAL with Core,
  phat (`~/phat`), mpp_utils (`~/mpfree/mpp_utils_mod`), scc
  (`~/chain_complex_format`). AIDA/mpfree are called by
  `include/aida_preprocess.hpp` for non-`.sccsum` inputs.
- `interleaving/` links the installed grlina library (Persistence-Algebra,
  source in `~/Persistence-Algebra`).

## Layout

- `play.cpp`: the main program (A0 arrangement, max F, `--distance`).
  Running `build/play` without arguments prints the usage with all flags.
- `include/matching_distance.h`: slice barcodes, F, bottleneck distance,
  the interval-filtered F (`namespace filtered`).
- `include/colored_arrangement.h`: red/green incremental insertion, face
  bounds, local phase. `include/bar_box_bound.h`: the bar-box bound.
- `bench.py`: regression and benchmark sets (`python3 bench.py -h`).
- `interleave_bench.py`: the same for the interleaving bracket (`finite`,
  `random`); same results-file format, resume, and `--results`/`--fresh`.
  `--dim 1` writes `tests/interleaving_*_dim1.txt`, separate from the H0 files.
- `interleaving/`: C++ decision tool for interleavings of summand pairs
  (`interleave_decide`, batch mode) on grlina.
- `notes/<topic>/`: write-ups (LaTeX) and experiment scripts per topic;
  `notes/interleaving_upper_bound/` holds the Python bracket pipeline
  (`interleave.py`, `hom_grlina.py`, `play_lines.py`, `backend_compare.py`).
- `data_benchmarks/` (gitignored): input instances, e.g. `shapes/*.sccsum`.

## Correctness invariants

- F and the matching distance are **exact**: CGAL `FT`
  (`Lazy_exact_nt<gmpq>`). Faster paths (interval filters, caches,
  thresholds) may only decide comparisons; results must stay bit-identical
  to the exact path. `play --no-filter` evaluates F exactly throughout:
  compare against it after touching F.
- Thresholded F (`F_above`, `--threshold-F`) returns delta whenever
  F <= delta; it is only valid where values <= delta serve as upper
  bounds.
- grlina compares grades exactly; the Python code uses a tolerance
  `TOL = 1e-12`. Candidate epsilons passed to the grlina tool must be the
  exact candidate plus `NUDGE = 4e-13`, never a rounded value (a 10-digit
  rounding once turned a found interleaving into "Hom = 0").

## Checks after changing C++ code

```sh
python3 bench.py small --distance   # known values, seconds
python3 bench.py small
python3 bench.py medium --distance  # minutes
```

For changes to F or the bottleneck, also compare `finite --distance`
(~40 min) with and without the change, row by row (max_F, distance,
distance_status, evaluations).

## Benchmarks

- `bench.py` writes result files into `tests/` by default (gitignored, so
  overwritten results cannot be recovered). For test runs pass
  `--results <scratch path> --fresh`, and use `--play <binary>` to test a
  specific build.
- Finished results files are column-aligned with runs of tabs: parse them
  with `re.split(r"\t+", line)`.
- Long runs: run in the background with a `timeout`; report timings with
  the build type and the number of cores used.
