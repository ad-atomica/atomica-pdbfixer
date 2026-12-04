# Label the fork's version

## Intent

Projects that depend on this fork need to tell it apart from upstream
PDBFixer. Before this change, the fork built `pdbfixer 1.12.0`, the same name
and version as the upstream release. A lockfile, `pip show pdbfixer`, or a
cached wheel could not show which build an environment contained.

The version in `setup.py` is now `1.12.0+atomica.1`. The distribution name
stays `pdbfixer`, so `import pdbfixer` is unchanged. Under PEP 440, the fork
satisfies `pdbfixer==1.12.0`, `pdbfixer>=1.12`, and `pdbfixer<=1.12.0`, but
not `pdbfixer>1.12.0`. The installed metadata and the wheel filename carry
the full label.

The `__version__ = "1.7"` attribute in `pdbfixer/pdbfixer.py` is upstream's
and stays unchanged. Use `importlib.metadata.version("pdbfixer")` to read the
installed version.

## References

The fork baseline is `a82bf59` on `main`, which follows upstream commit
`ef67825`. No issue tracks this change. It prepares the first fork release,
`v1.12.0+atomica.1`, which is built from this commit. [Upstream commit ef67825](https://github.com/openmm/pdbfixer/commit/ef678254109cda7fb7d9d949a2d4ac2dce9ecb7a) · [PEP 440 local version identifiers](https://peps.python.org/pep-0440/#local-version-identifiers)

## Commit rationale

| Commit (subject or SHA) | What changed | Why it was needed |
| --- | --- | --- |
| `build: label the fork's version 1.12.0+atomica.1` | Set `__version__` in `setup.py` to `1.12.0+atomica.1` and added this report. | Installed metadata, wheel names, and lockfiles now identify the fork while existing requirements on `pdbfixer` still match. |

## Reapplying after an upstream update

Upstream never sets a local version label, so check `__version__` in
`setup.py` after each upstream merge. If upstream changed its version, that
line conflicts or loses the label. Set it to the new upstream version with
`+atomica.1`, for example `1.13.0+atomica.1`. For each later fork release on
the same upstream version, increase the number after `atomica.`.

## Verification

Set `rev` to the revision to build. It defaults to `HEAD`.

```sh
rev=${rev:-HEAD}
workdir=$(mktemp -d)
git archive "$rev" | tar -x -C "$workdir"
(cd "$workdir" && uv build --wheel)
ls "$workdir"/dist
unzip -p "$workdir"/dist/*.whl '*.dist-info/METADATA' | grep '^Version:'
uv run --no-project --with packaging python -c '
from packaging.specifiers import SpecifierSet
for spec in ("==1.12.0", ">=1.12", "<=1.12.0", ">1.12.0", "<1.12.1"):
    print(spec, "1.12.0+atomica.1" in SpecifierSet(spec))'
```

With `rev=a82bf59`, the baseline, the build produces
`pdbfixer-1.12.0-py3-none-any.whl` with `Version: 1.12.0`. With this change,
it produces `pdbfixer-1.12.0+atomica.1-py3-none-any.whl` with
`Version: 1.12.0+atomica.1`. The specifier check prints `True` for every
specifier except `>1.12.0`.

### Cumulative regression benchmark

The same environment builds and installs each revision's wheel offline. The installed version changed from 1.12.0 to 1.12.0+atomica.1. The cases check the wheel and metadata, version ordering and seven PEP 440 requirements, including exact upstream and local-label pins.

The benchmark passed 6/10 cases on `a82bf59` and 10/10 on `600f491`. [Cases](../benchmarks/test_distribution.py) · [Per-case measurements](data/historical-regressions.csv) · [Comparison commands](2026-12-03-manual-regression-benchmark.md#historical-comparisons)
