# Build the packaging benchmark from the selected source tree

## Intent

Exercise the distribution a contributor would build from the selected revision or current working tree, including its exact license text.

## References

This change builds on `87b54aa` in the cumulative benchmark stack for [PR #31](https://github.com/ad-atomica/atomica-pdbfixer/pull/31). [Issue #52](https://github.com/ad-atomica/atomica-pdbfixer/issues/52)

## Commit rationale

| Commit | What changed | Why it was needed |
| --- | --- | --- |
| `fix: benchmark wheels built from the complete selected source` | Build from the full revision archive or stage tracked and nonignored working-tree files. Isolate the selected library import and inspect the license in the resulting wheel. | The previous staging allowlist omitted LICENSE and top-level packaging inputs. |

## Reapplying after an upstream update

Keep the selected archive outside the checkout and expose only its library on the benchmark import path. In working-tree mode read the Git file inventory and copy current contents and symlinks. Exclude deleted files and ignored build products. Compare member names and license bytes with a clean build of the same source.

## Verification

The baseline wheel omitted the license and had 77 members versus 78 in the clean revision build. The new license check compares the archived bytes to the selected source. Thirteen working-tree controls cover edits, deletions, renames, top-level configuration, a new package, paths with spaces, symlinks and ignored files. The historical distribution comparison also includes the license on both revisions. The working-tree and pinned-revision benchmark wheels each matched the clean build in all 78 member names and every member’s bytes, including RECORD. [Regression cases](../benchmarks/test_wheel_sources.py)

`mise run benchmark 87b54aa` passed 203 cases and `mise run benchmark` passed 203. Both commands use this checkout’s benchmark checks. The before-and-after comparison above measures the change to the checks themselves.
