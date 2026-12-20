#!/bin/sh
# Run in the activated development environment described in DEVELOPMENT.md.
set -eu
cd "$(dirname "$0")/.."
case "$*" in
  ""|-q) full=no ;;
  -c) full=yes ;;
  *) echo "Usage: $0 [-q (quick) | -c (comprehensive)]" >&2; exit 2 ;;
esac
if [ "$full" = yes ]; then
  : "${RANDOMPACK_ROOT:?Set RANDOMPACK_ROOT to a built Randompack release checkout}"
  test -d "$RANDOMPACK_ROOT/build/src" || exit 1
  export RANDOMPACK_ROOT
fi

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

if [ "$full" = yes ]; then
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
  export VARMAPACK_ROOT="$PWD"
  matlab -batch "cd(getenv('VARMAPACK_ROOT')); addpath(fullfile(pwd,'matlab')); build_varmapack_mex(getenv('RANDOMPACK_ROOT')); test_varmapack"
fi
