#!/bin/sh
# Use a fresh venv with pip for each source or index, independent of the checkout.
set -eu
cd "$(dirname "$0")/.."
if [ "$#" -ne 2 ]; then
  echo "Usage: $0 X.Y.Z sdist|testpypi|pypi" >&2
  exit 2
fi
version=$1
case "$2" in
  sdist) archive="$PWD/nogit/release-$version/varmapack-$version.tar.gz" ;;
  testpypi) index=https://test.pypi.org/simple/ ;;
  pypi) index=https://pypi.org/simple/ ;;
  *) echo "Expected sdist, testpypi or pypi" >&2; exit 2 ;;
esac

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -m venv "$tmp/env"
py="$tmp/env/bin/python"
if [ "$2" = sdist ]; then
  "$py" -m pip install --no-cache-dir "$archive"
else
  "$py" -m pip install --index-url https://pypi.org/simple/ \
    'numpy>=1.22' 'numpy<2.3; python_version < "3.14" and platform_machine == "aarch64"' \
    'randompack>=0.1.10'
  # Avoid accidentally accepting a wheel from another configured index.
  PIP_CONFIG_FILE=/dev/null PIP_EXTRA_INDEX_URL= PIP_FIND_LINKS= \
    "$py" -m pip install --no-deps --only-binary=:all: --no-cache-dir \
      --index-url "$index" "varmapack==$version"
fi
"$py" -m pip check
"$py" -I scripts/smoke-python.py "$version"
