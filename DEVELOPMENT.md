# Varmapack Development

This file describes local development of the C library and its MATLAB, Python,
and R interfaces. For ordinary installation, see [README.md](README.md).

For a release, start with [Releases](#releases). The commands below run
from the repository root on macOS or Linux.

## Fresh checkout

Install Git, rsync, curl, uv, pkg-config, C, C++ and Fortran compilers and
BLAS (Accelerate on macOS, e.g. OpenBLAS development files on Linux).
Randompack's default build uses C++ for its tests. Install
the R tools below. Use Python 3.11 or newer for the development tools
and Sphinx. These commands use 3.13 and the build requirements in
[pyproject.toml](python/pyproject.toml). Activate the same environment
before every Meson command, including in new shells.

```sh
uv venv --python 3.13
. .venv/bin/activate
uv pip install meson-python meson ninja cython pytest build twine \
  'numpy>=2,<2.5' 'numpy<2.3; platform_machine == "aarch64"' \
  'randompack>=0.1.10' -r python/docs/requirements.txt
```

Use published Randompack releases for each interface. For C and MATLAB the
following example builds one released tag and installs it in an isolated
prefix. Choose a current compatible tag and record it. Keep the checkout
for the MATLAB gateways. Re-export both variables in a new shell.

```sh
export RANDOMPACK_ROOT="$PWD/nogit/randompack"
git clone --branch v0.1.12 --depth 1 https://github.com/jonasson2/randompack.git "$RANDOMPACK_ROOT"
(cd "$RANDOMPACK_ROOT" && meson setup build --buildtype=release \
  --prefix="$RANDOMPACK_ROOT/install" --libdir=lib && meson install -C build)
export PKG_CONFIG_PATH="$RANDOMPACK_ROOT/install/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
pkg-config --atleast-version=0.1.10 randompack
```

With the R prerequisites installed, configure and test the checkout.

```sh
meson setup build --buildtype=release
uv pip install -e python --no-build-isolation
scripts/test-all.sh -q
```

The quick run checks version fields, synchronized sources, release and Markdown
tools, the uv lockfile, the C build and tests, the editable Python package and
the R package. Run `scripts/test-all.sh -c` for a release candidate. It adds
200,000-replicate statistical checks, C and Python quickstarts, a local
R package build and check, a Sphinx build with warnings treated as errors,
and the public MATLAB MEX tests. The R archive under `build/r-check/`
is for testing only. Build the submission archive from the release tag.

The MATLAB tests need `matlab` on PATH, a configured C compiler
(`mex -setup C`) and the built Randompack checkout above. They rebuild
the public gateways with `build_varmapack_mex` and run `test_varmapack`.
The [reference fixtures](#matlab-reference-implementation) are separate.

To split testing, run `scripts/test-all.sh -c --no-matlab` on the first
host. On the MATLAB host check out the same commit, build the same Randompack
release as above, set both environment variables and run

```sh
meson setup build --buildtype=release
scripts/test-all.sh --matlab-only
```

The MATLAB host needs only the native build tools, Meson, Ninja and MATLAB.
Both runs must pass.

## C library

### Configure and build

Varmapack development uses an installed Randompack release. Install it
system-wide or under `~/.local` as described in the root README, including the
`PKG_CONFIG_PATH` setting for a user-local installation. Before configuring
Varmapack, verify that `pkg-config` finds it:

```sh
pkg-config --modversion randompack
pkg-config --cflags --libs randompack
```

Meson obtains the Randompack compiler and linker flags through `pkg-config`; no
Randompack paths need to be passed to `meson setup`. From the repository root,
configure and build an optimized development tree:

```sh
meson setup build --buildtype=release
ninja -C build
```

For an existing build directory whose Meson configuration has changed, use:

```sh
meson setup build --reconfigure
```

### Test

Run all C tests with:

```sh
meson test -C build --print-errorlogs
```

This runs `RunTests`, including the Lyapunov-solver checks, and `AgainstMatlab`.
`AgainstMatlab` normally uses the checked-in MATLAB reference fixtures, so
MATLAB is not needed for the ordinary C test run.

### Compiler checks

Use `scripts/compiler-check.sh` to recreate a release build for an explicit C
compiler, Fortran compiler, and BLAS provider, then run the C test suite:

```sh
scripts/compiler-check.sh -c clang -f gfortran -b openblas
```

The build directory is named from that compiler combination. `-s` instead
creates a debug build with C address and undefined-behavior sanitizers. On Elja
and Spark1, source the ignored machine-local preparation helper first; use
`scripts/elja/prepare.sh -h` or `scripts/spark1/prepare.sh -h` for its compiler
and library options.

## Internal matrix exponential

`src/mb05odGateway.h` declares the internal C call
`mb05odGateway(A, delta, n, E, accuracy)`, computing `E = exp(delta*A)` for
column-major real matrices. It preserves `A` (unless `E == A`) and leaves `E`
unchanged on failure. The optional `mb05od_accuracy` receives the SLICOT
`MDIG`, `IDIG`, and `IWARN` values. A successful return with a nonzero warning
must be assessed by the caller; it does not imply full accuracy.

The gateway uses SLICOT MB05OD with balancing and Padé order 9. MB05OD and
its two SLICOT dependencies, MB04MD and MB05OY, are bundled unchanged in
`src/mb05od-complete.F`, with provenance, license, and SciPy-OpenBLAS symbol
mapping in the preamble. No system SLICOT installation is needed. Matrix-drift
OU uses `mb05odExponential` without balancing on a scaled Van Loan block matrix;
the diagonal persistence-time path does not use the gateway.
With GNU Fortran, `meson test` also compiles this source using
`-std=f2008 -pedantic-errors -Werror`, independently of the ordinary build's
warning suppression for bundled Fortran. This retains the upstream labelled
DO loops, which Fortran 2008 permits.

## MATLAB reference implementation

The independent MATLAB reference functions are in `matlab-reference/`. They use
small test-only MEX gateways for the needed Randompack functions. The gateways
are platform-specific and not tracked by Git.

Before running the MATLAB reference tests on a new machine, build the Randompack
gateways. The Randompack source tree must already have been built in its `build`
directory:

```matlab
mex -setup C                         % only needed once per MATLAB installation
addpath("tests/matlab")
build_randompack_mex("/path/to/randompack")
```

From the Varmapack repository root, run the MATLAB reference tests and refresh
the comparison fixtures with:

```matlab
cd("matlab-reference/tests")
run_reference_tests
cd("../../tests")
matlabcompare
```

Then run the C comparison from the repository root:

```sh
meson test -C build AgainstMatlab --print-errorlogs
```

`matlabcompare` rewrites `tests/matlabcompare.txt` and
`tests/matlabcompare-rolling.txt`. Review and commit deliberate fixture changes.

## Python package

### First-time setup

Use the environment from [Fresh checkout](#fresh-checkout).
To reinstall the editable package after metadata or dependency changes, run

```sh
uv pip install -e python --no-build-isolation
python -c "import varmapack; print(varmapack.__file__)"
```

For the Python build, Randompack supplies its C API through the installed
Python package. A separately installed Randompack C library is not required.

### Randompack interoperability

The Randompack extension exposes a private, versioned function table through
the `randompack._core._C_API` capsule. Varmapack imports that table when its
extension is loaded, and therefore does not link against `librandompack`.

When `Model.sim()` or `testcase()` receives a `randompack.Rng`, Varmapack uses
the borrowed `randompack_rng *` supplied by that object. Randompack retains
ownership, so the Python object must remain alive for the duration of the call.
When no generator is supplied, Varmapack creates and frees a temporary RNG
through the same function table.

### After changing C or Cython sources

The Python package compiles the synchronized source snapshot in `python/src/`,
not the top-level `src/` directory. After changing `src/`, synchronize it before
testing or importing a rebuilt extension:

```sh
scripts/syncpy.sh
```

Restart an active Python or Jupyter session after rebuilding the extension.

### Test and document

Run the Python tests with:

```sh
python -m pytest -q python/tests
```

Build and open the Python documentation with:

```sh
cd python/docs
make html
make open
```

## R package

Install R (>= 4.0), its development toolchain, Pandoc and LaTeX for the PDF
manual. Use the published Randompack R package (>= 0.1.10). Install
dependencies into the library used by each R version you test with.

```sh
Rscript --vanilla -e 'install.packages(c("randompack", "R6", "testthat", "knitr", "rmarkdown", "devtools", "pkgload"), repos="https://cloud.r-project.org")'
Rscript --vanilla -e 'stopifnot(packageVersion("randompack") >= "0.1.10", packageVersion("testthat") >= "3.0.0")'
```

To install the development package locally, run

```sh
scripts/syncR.sh
R CMD INSTALL --preclean r-package
```

`syncR.sh` copies the C source snapshot to `r-package/src/` and regenerates the
mathematical-description vignette include from `python/docs/math.md`. Run it
after every change to `src/` before rebuilding the R package. Edit shared
sources in `src/`. The R-specific files `init.c`, `varmapack_R.c`,
`RandompackRGateway.h` and `Makevars.in` are maintained in `r-package/src/`.

Run the R tests and package check with:

```sh
Rscript -e 'testthat::test_local("r-package")'
R CMD build r-package
R CMD check --as-cran varmapack_*.tar.gz
```

R interface documentation is written as roxygen comments in `r-package/R/`.
After changing it, regenerate the manual pages, namespace, and README (requires
the `devtools` package):

```sh
Rscript -e 'devtools::document("r-package")'
Rscript -e 'devtools::build_readme("r-package")'
```

## Source synchronization and versions

The C sources are canonical. `scripts/syncpy.sh` and `scripts/syncR.sh` copy
them to the Python and R package trees respectively. Run the relevant script
before building or testing an interface after changing `src/`.

Edit the root README in `README.in` and run `scripts/generate-readme.sh`.
The R README is generated from `r-package/README.Rmd`. Check the shared
version and source snapshots without modifying them with
`python3 scripts/release.py check`. For a version change use
`scripts/set_version.sh "$version"` as described in the release guide.

## Benchmarking

The regular timing programs are described in the root README:

- `TimeSimulate` compares the common named-testcase workload across C, MATLAB,
  and Python.
- `TimeScalability` varies one model characteristic at a time around a reference
  workload.

Two specialized programs investigate the startup covariance solvers. Build them
from the repository root with:

```sh
ninja -C build benchmark/TimeSetup benchmark/TimeBreakEven
```

`TimeSetup` measures complete startup work, reporting the VYW and SLICOT
Lyapunov solver portions separately. Run it with:

```sh
build/benchmark/TimeSetup
```

`TimeBreakEven` compares only those two solvers over a grid of model orders and
dimensions. Summarize its crossover tables with:

```sh
build/benchmark/TimeBreakEven -t 0.05 | \
  awk -f benchmark/SummarizeBreakEven.awk
```

Cross-platform crossover results, including the averaged cutoffs used for
automatic solver selection, are recorded in `vyw-slicot-breakeven.txt`.

All benchmark programs accept `-h` for workload and timing options.

## Releases

Use [RELEASING.md](RELEASING.md) on current main to start or resume.
Run `scripts/release-status.sh --version X.Y.Z` first. Prepare a clean
candidate using [Fresh checkout](#fresh-checkout) and complete all checks
including MATLAB before the GitHub trial. Keep the tested SHA,
review links, checksums and pending confirmations in the shared handoff
described in the guide. A new maintainer must be able to retrieve the exact
checked archives without access to the previous checkout.
