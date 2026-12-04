# Contributing to this fork

- **MUST** search open and closed GitHub issues when you discover a bug. Create a new issue with the `gh-issue-create` skill only if no existing issue covers the bug and it does not make sense to fix it in the current PR or PR stack. Include evidence of the bug, such as failing test output or a reproducible example showing expected and actual behavior.
- **MUST** make minimal changes to keep this fork as close to upstream PDBFixer as possible.
- **MUST** submit each minimal fix in its own pull request.
- **MUST** keep each fix in a single commit.
- **MUST** add regression benchmark cases in the same PR as each behavior improvement. Include at least 10 diverse cases whenever feasible, varying relevant inputs, structures, or edge conditions. If fewer than 10 meaningful cases are feasible, add as many as you can and explain the smaller set in the fix report. Run the cumulative benchmark and cite the cases and their before-and-after measurements in the report. [Benchmark instructions](README.md#regression-benchmark)
- **MUST** accept equally good or better benchmark outcomes. For a quality metric, record which direction is better, the known-good value for the case and its numerical tolerance. Update the reference when an improvement reliably exceeds the tolerance. Use exact checks for correctness guarantees such as preserving supplied coordinates and returning the required bonds.
- **MUST** use the standard template for a report under `docs/`. Describe and justify each commit, state the intended behavior, and explain how to reimplement and verify the change after an upstream PDBFixer update. [Report template](docs/REPORT_TEMPLATE.md)
