#!/bin/sh
set -eu
SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
REPO_ROOT=$(dirname "$SCRIPT_DIR")
cd "$REPO_ROOT"

sync_sources() {
  rsync "$@" --delete \
    --exclude='.DS_Store' \
    --exclude='meson.build' \
    --exclude='printX.c' \
    --exclude='tests/' \
    --exclude='varmapack.def' \
    src/ \
    python/src/
}

if [ "${1:-}" = --check ]; then
  changes=$(sync_sources -rcni --exclude='*.o' --exclude='*.so' --exclude='*.dll')
  if [ -n "$changes" ]; then
    echo "$changes" >&2
    echo "Run scripts/syncpy.sh to refresh sources" >&2
    exit 1
  fi
  cmp LICENSE python/LICENSE
  exit 0
fi

sync_sources -avc
cp -f LICENSE python/LICENSE
