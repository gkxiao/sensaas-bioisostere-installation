#!/usr/bin/env bash
# Run inside the activated conda/mamba env.
set -e
DIR="$(cd "$(dirname "$0")" && pwd)"

python -m pip install --no-input -r "$DIR/requirements.txt"
# open3d 0.12.0 declares a stale dependency on the deprecated "sklearn" shim package,
# so install it without dependency resolution (its real deps are in requirements.txt)
python -m pip install --no-input --no-deps open3d==0.12.0

python - <<'PY'
import numpy, rdkit, open3d, sklearn, scipy
print("OK:", numpy.__version__, rdkit.__version__, open3d.__version__, sklearn.__version__, scipy.__version__)
PY
