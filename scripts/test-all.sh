#!/bin/sh
# Run in the activated development environment described in DEVELOPMENT.md.
set -eu
cd "$(dirname "$0")/.."

test_matlab() {
  export RANDOMPACK_ROOT VARMAPACK_ROOT="$PWD"
  matlab -batch "cd(getenv('VARMAPACK_ROOT')); addpath(fullfile(pwd,'matlab')); \
    build_varmapack_mex(getenv('RANDOMPACK_ROOT')); test_varmapack"
}

case "$*" in
  ""|-q) mode=quick ;;
  "-c --no-matlab") mode=split ;;
  -c|--matlab-only)
    : "${RANDOMPACK_ROOT:?Set RANDOMPACK_ROOT to a built Randompack release checkout}"
    test -d "$RANDOMPACK_ROOT/build/src" || exit 1
    if [ "$1" = --matlab-only ]; then
      ninja -C build
      test_matlab
      exit 0
    fi
    mode=full ;;
  *) echo "Usage: $0 [-q | -c [--no-matlab] | --matlab-only]" >&2; exit 2 ;;
esac

python3 scripts/release.py check
python3 tests/test_release.py
python3 scripts/test_process_markdown.py
uv lock --directory python --check
ninja -C build
meson test -C build --print-errorlogs
python3 - <<'PY'
from pathlib import Path
import varmapack
if not Path(varmapack.__file__).samefile("python/varmapack/__init__.py"):
    raise SystemExit("Install this checkout in editable mode (see DEVELOPMENT.md)")
if varmapack.__version__ != Path("VERSION").read_text().strip():
    raise SystemExit("Reinstall the editable package after a version change")
PY
python3 -m pytest -q python/tests
Rscript --vanilla -e 'testthat::test_local("r-package", reporter="summary", stop_on_failure=TRUE)'

if [ "$mode" != quick ]; then
  (cd build/tests && ./RunTests -C -v)
  build/examples/QuickStart
  python3 python/examples/quickstart.py
  mkdir -p build/r-check
  (cd build/r-check
   R CMD build ../../r-package
   R CMD check "varmapack_$(cat ../../VERSION).tar.gz")
  # Autosummary rewrites tracked reference pages in the source directory.
  docs=$(mktemp -d)
  trap 'rm -rf "$docs"' EXIT
  cp python/pyproject.toml "$docs/"
  cp -R python/examples "$docs/"
  rsync -a --exclude=_build python/docs/ "$docs/docs/"
  python3 -m sphinx -W -q -E -b html "$docs/docs" build/docs
  if [ "$mode" = split ]; then
    echo "MATLAB pending. Run scripts/test-all.sh --matlab-only at the same commit."
  else
    test_matlab
  fi
fi
