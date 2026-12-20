#!/bin/sh
set -eu
SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
REPO_ROOT=$(dirname "$SCRIPT_DIR")
cd "$REPO_ROOT"

sync_sources() {
  rsync "$@" --delete \
    --exclude='*_R.c' \
    --exclude='init.c' \
    --exclude='Makevars' \
    --exclude='Makevars.in' \
    --exclude='RandompackRGateway.h' \
    --exclude='varmapack_R.c' \
    --exclude='.DS_Store' \
    --exclude='meson.build' \
    --exclude='printX.c' \
    --exclude='tests/' \
    --exclude='varmapack.def' \
    src/ \
    r-package/src/
}

vignette=r-package/vignettes/includes/math.Rmd
generate_math() {
  python3 "$SCRIPT_DIR/process-markdown.py" --root "$REPO_ROOT" \
    --drop-first-heading python/docs/math.md "$1"
}

if [ "${1:-}" = --check ]; then
  changes=$(sync_sources -rcni --exclude='*.o' --exclude='*.so' --exclude='*.dll')
  if [ -n "$changes" ]; then
    echo "$changes" >&2
    echo "Run scripts/syncR.sh to refresh sources" >&2
    exit 1
  fi
  cmp LICENSE r-package/inst/THIRD-PARTY-NOTICES
  tmp=$(mktemp)
  trap 'rm -f "$tmp"' EXIT
  generate_math "$tmp"
  cmp "$tmp" "$vignette"
  exit 0
fi

sync_sources -avc
cp -f LICENSE r-package/inst/THIRD-PARTY-NOTICES
generate_math "$vignette"
