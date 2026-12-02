#!/bin/bash
# Build script of the opengbsa-base output (see meta.yaml).
bash "${RECIPE_DIR}/install_tprparser.sh" || true
python -m pip install . --no-deps --ignore-installed -vv
