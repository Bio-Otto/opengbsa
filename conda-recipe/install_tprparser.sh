#!/bin/bash
# Installs TprParser into opengbsa-base when conda-recipe/wheels/ holds a wheel
# for this platform and Python. TprParser provides the optional native GROMACS
# .tpr support; see THIRD_PARTY_LICENSES.md for its license (GPLv3, separate from
# opengbsa's own MIT license). conda-build gives pip no package index, so the
# wheel must be in place before the build: on Linux the release workflow
# downloads it from PyPI (wheels for Python 3.8 to 3.14):
#   pip download --no-deps --only-binary=:all: --python-version 3.12 \
#       --platform manylinux_2_28_x86_64 tprparser==0.1.66 -d conda-recipe/wheels
# The macOS wheel is built from TprParser's source release by
# .github/workflows/build-tprparser-macos.yml and kept in the repository. Its
# absence does not fail the build: every other input format and feature works
# without it, and build_base.sh tolerates this script failing.
set -uo pipefail

PYVER=$(python -c "import sys; print(f'{sys.version_info.major}{sys.version_info.minor}')")
PLATFORM=$(python -c "import sys; print(sys.platform)")
WHEEL_DIR="$(dirname "${BASH_SOURCE[0]}")/wheels"

shopt -s nocaseglob
for whl in "$WHEEL_DIR"/tprparser-*-cp${PYVER}-*.whl; do
    [[ -e "$whl" ]] || continue
    case "$whl" in
        *manylinux*) [[ "$PLATFORM" == "linux" ]] || continue ;;
        *macosx*) [[ "$PLATFORM" == "darwin" ]] || continue ;;
        *) continue ;;
    esac
    echo "Installing TprParser wheel: $whl"
    python -m pip install --no-deps "$whl"
    break
done
shopt -u nocaseglob

# TprParser declares typing_extensions<=4.12.2 but imports only TypeAlias, which
# every typing_extensions release provides. The cap makes `pip check` report a
# conflict with the newer typing_extensions that other packages need, so it is
# removed from the installed metadata (tested with typing_extensions 4.16).
SITE=$(python -c "import sysconfig; print(sysconfig.get_paths()['purelib'])")
for meta in "$SITE"/[Tt]pr[Pp]arser-*.dist-info/METADATA; do
    [[ -f "$meta" ]] || continue
    sed -i.bak -E 's/^(Requires-Dist: typing[_-]extensions)[ (]*<=[0-9.]+\)?/\1/' "$meta" && rm -f "$meta.bak"
done
