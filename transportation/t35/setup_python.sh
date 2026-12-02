#!/usr/bin/env bash
# Python environment for src/height_search, src/search_on_pairs and transportation/t35: a virtual environment in the repository
# (.venv-t35, ignored by git) with numpy, scipy, highspy and python-sat.  Works with any python3 ≥ 3.10
# (Homebrew's "externally managed" Python included, since nothing is installed system-wide).
#
#   transportation/t35/setup_python.sh [PYTHON]      (default: python3 on PATH)
#
# transportation/t35/repro_run.py uses .venv-t35/bin/python3 when it exists (or $QT_PYTHON).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
PY=${1:-python3}
VENV="$ROOT/.venv-t35"
command -v "$PY" >/dev/null || { echo "no $PY on PATH; on macOS: brew install python  (or give the path of a python3)"; exit 1; }
echo "using $($PY --version 2>&1) at $(command -v "$PY")"
[ -x "$VENV/bin/python3" ] || "$PY" -m venv "$VENV"
"$VENV/bin/python3" -m pip install --quiet --upgrade pip
"$VENV/bin/python3" -m pip install --quiet numpy scipy highspy python-sat
"$VENV/bin/python3" - <<'PYEOF'
import numpy, scipy, highspy, pysat
from pysat.solvers import Solver
s = Solver(name="cadical195"); s.add_clause([1, 2]); s.add_clause([-1]); assert s.solve(); s.delete()
h = highspy.Highs(); h.setOptionValue("output_flag", False)
print("numpy", numpy.__version__, "scipy", scipy.__version__, "python-sat", pysat.__version__, "highspy ok, CaDiCaL ok")
PYEOF
echo "ready: $VENV/bin/python3"
