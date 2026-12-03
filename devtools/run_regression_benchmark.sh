#!/usr/bin/env bash
# Run the working tree's benchmark cases against this checkout or a Git revision.
set -euo pipefail

if (( $# > 1 )); then
    echo "usage: mise run benchmark [revision]" >&2
    exit 2
fi

repo=$(cd "$(dirname "$0")/.." && pwd)
cd "$repo"
source_dir=$repo
revision="working tree at $(git rev-parse --short HEAD)"
if (( $# == 1 )); then
    revision=$(git rev-parse --verify --end-of-options "${1}^{commit}")
    source_dir=$(mktemp -d)
    trap 'rm -rf "$source_dir"' EXIT
    git archive "$revision" pdbfixer 'setup.*' | tar -x -C "$source_dir"
fi

echo "PDBFixer $revision"
export OPENMM_CPU_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH="$source_dir:$repo"
.venv/bin/python -P -c 'import platform, numpy, openmm; print(f"Python {platform.python_version()}, NumPy {numpy.__version__}, OpenMM {openmm.__version__}")'
# Keep the current tests and data, but import PDBFixer from the selected source.
.venv/bin/python -P -m pytest --import-mode=importlib -q -rP --tb=short benchmarks
