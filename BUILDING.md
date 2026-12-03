# Building the code — Windows, Linux, macOS

Two engines, two executables:

| engine | executable | build |
|---|---|---|
| Newtonian (`sph_newtonian star`, `sph_newtonian merge`) | `sph_newtonian.exe` / `sph_newtonian` | `build.ps1`, `make`, or the g++ line below |
| Relativistic XCFC (`star`, `merge`) | `xcfc_evolve_eqrescale.exe` | `build_xcfc.ps1` or the g++ line below |

Requirements everywhere: a C++17 compiler with **OpenMP** (GCC ≥ 10
recommended; the project develops on GCC/MinGW-w64 16.1), and Python >= 3.10.
Install the Python runtime/test stack with `python -m pip install -r
requirements.txt` (NumPy, Matplotlib, SciPy, ImageIO, and ImageIO-FFmpeg).
**Never add `-ffast-math`**:
it implies `-ffinite-math-only`, which deletes the NaN/Inf guards the
primitive recovery and the conservation instruments depend on. The
machine-precision conservation sums are measurement instruments here, not
decoration.

The canonical flag set (identical on all platforms unless noted):

```
-O3 -march=native -fopenmp -std=c++17 -Wall -Wextra
```

`-static` is added on Windows for a self-contained .exe; drop it where noted
below. `build.ps1` and the `Makefile` build the Newtonian executable without
the warning flags `-Wall -Wextra`. The `Makefile` uses the Windows flag set:
it always links with `-static` and names the output `sph_newtonian.exe`. On macOS, and
on Linux without the static libraries, use the g++ lines below instead of
`make`.

## Windows (the development platform)

Install MinGW-w64 GCC (e.g. WinLibs via winget, or MSYS2 `mingw-w64-ucrt-x86_64-gcc`),
make sure `g++` is on PATH, then:

```powershell
.\build.ps1              # Newtonian sph_newtonian.exe
.\build_xcfc.ps1         # XCFC production executable (one exe, nothing else)
.\build_xcfc_tests.ps1   # compile every focused harness (does not run them)
```

The automatic Group A suite is explicitly limited to non-physical unit tests;
it never runs the production executable, a physical star/ID solve, or a test
that calls `evolve()`. Build into an isolated directory and run it with:

```powershell
.\build_xcfc_tests.ps1 -OutDir build\group-a -RunGroupA
```

The production `--selftest` is not part of Group A: it builds physical initial
data and calls `evolve()`. The build scripts never launch it.

All three PowerShell builders accept `-Portable` (uses `-O2` and drops
`-march=native` and `-static`) and `-OutDir PATH`. With no arguments they do
the local Windows build described above. This is shared build portability
only: the Newtonian and standalone XCFC source trees and executables are
independent.

## Linux

```bash
# Newtonian
g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -o sph_newtonian src/main.cpp

# XCFC (the one relativistic executable)
g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra \
  -o xcfc_evolve_eqrescale \
  src/xcfc_main.cpp src/xcfc_evolve.cpp src/xcfc_binary_id.cpp \
  src/xcfc_binary_relax.cpp src/xcfc_combustion.cpp src/xcfc_vector.cpp \
  src/xcfc_id.cpp src/xcfc_surface.cpp src/xcfc_prim.cpp src/xcfc_tov.cpp \
  src/xcfc.cpp src/xcfc_rr_bt_bridge.cpp src/xcfc_rr_bt.cpp
```

`-static` is optional on Linux (needs static libstdc++/libgomp packages;
dynamic linking is fine for local use). Any GCC ≥ 10 works; Clang ≥ 12 with
`libomp` also compiles the tree.

## macOS

Apple's `clang` ships **without OpenMP**, so use Homebrew GCC (simplest):

```bash
brew install gcc
# find your version suffix: g++-14, g++-15, ...

# Newtonian
g++-14 -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -o sph_newtonian src/main.cpp

# XCFC (the one relativistic executable)
g++-14 -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra \
  -o xcfc_evolve_eqrescale \
  src/xcfc_main.cpp src/xcfc_evolve.cpp src/xcfc_binary_id.cpp \
  src/xcfc_binary_relax.cpp src/xcfc_combustion.cpp src/xcfc_vector.cpp \
  src/xcfc_id.cpp src/xcfc_surface.cpp src/xcfc_prim.cpp src/xcfc_tov.cpp \
  src/xcfc.cpp src/xcfc_rr_bt_bridge.cpp src/xcfc_rr_bt.cpp
```

Do **not** pass `-static` on macOS (unsupported). On Apple Silicon,
`-march=native` targets the M-series core and is fine; if Homebrew GCC
complains, `-mcpu=native` is the spelling it wants. The alternative to GCC is
Apple clang + `brew install libomp` with
`-Xpreprocessor -fopenmp -lomp -I$(brew --prefix libomp)/include -L$(brew --prefix libomp)/lib`,
but GCC is the tested path.

## Reproducibility notes (all platforms)

- Results are deterministic **at a fixed thread count**; the initial-data
  relaxation differs at the ~1.6e-14 level between thread counts (OpenMP
  reduction ordering). XCFC receipts record the thread count.
- Source layout: `src/*.cpp|hpp` is production; `src/tests/` holds test
  harnesses (built by `build_xcfc_tests.ps1`, or the same g++ pattern with
  `-I src`).
- `python tools/run_unit_checks.py --bin-dir PATH` runs only the explicit
  Group A manifest, uses temporary output paths, reports every physical,
  `evolve()`-calling or diagnostic test as skipped, and returns nonzero on an
  automatic failure. It looks for `<name>.exe` in that directory on every
  platform, and its Markdown link check lists files with `git ls-files`, so
  run it inside a git checkout.

## After building: where to start

`docs/EXAMPLES_XCFC.md` (XCFC manual with worked examples),
`docs/CONFIG_MANUAL.md` (every config option in plain language),
`EXAMPLES_NEWTONIAN.md` (Newtonian engine). Summarize a finished XCFC run with:

```bash
python tools/run_report.py runs/<TAG>     # the unified report
python tools/explain_run.py runs/<TAG>    # the plain-language narrative
```
