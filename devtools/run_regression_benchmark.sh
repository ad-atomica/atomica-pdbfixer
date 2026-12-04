#!/usr/bin/env bash
# Run the working tree's benchmark cases against this checkout or a Git revision.
set -euo pipefail

if (( $# > 1 )); then
    echo "usage: mise run benchmark [revision]" >&2
    exit 2
fi

repo=$(cd "$(dirname "$0")/.." && pwd)
cd "$repo"
pythonpath=$repo
label="working tree at $(git rev-parse --short HEAD)"
if (( $# == 1 )); then
    revision=$(git rev-parse --verify --end-of-options "${1}^{commit}")
    label=$revision
    source_dir=$(mktemp -d)
    trap 'rm -rf "$source_dir"' EXIT
    git archive "$revision" pdbfixer 'setup.*' | tar -x -C "$source_dir"
    pythonpath="$source_dir:$repo"
fi

echo "PDBFixer $label"
export OPENMM_CPU_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$pythonpath
python=(uv run --no-project --python .venv python -P)
# Show which source was imported, since PYTHONPATH must take precedence over the editable install.
"${python[@]}" -c 'import platform, numpy, openmm, pdbfixer; print(f"Python {platform.python_version()}, NumPy {numpy.__version__}, OpenMM {openmm.__version__}, pdbfixer from {pdbfixer.__file__}")'
# Keep the current tests and data, but import PDBFixer from the selected source.
"${python[@]}" -m pytest --import-mode=importlib -q -rP --tb=short benchmarks
