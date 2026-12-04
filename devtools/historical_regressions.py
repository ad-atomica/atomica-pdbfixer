"""Regenerate docs/data/historical-regressions.csv from the cumulative benchmark.

Each comparison runs one improvement's cases against its parent and its fix with
devtools/run_regression_benchmark.sh.  A case's measurement is the lines it printed,
or the error that stopped it before it printed anything.

Usage: uv run --no-project --python .venv python devtools/historical_regressions.py [PR ...]
With PR numbers, only those rows are rerun and the others are kept.
"""

import csv
import os
import shlex
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from filelock import FileLock, Timeout

REPO = Path(__file__).resolve().parents[1]
OUTPUT = REPO / "docs" / "data" / "historical-regressions.csv"
FIELDS = [
    "pr",
    "case",
    "parent_revision",
    "parent_result",
    "parent_measurement",
    "fix_revision",
    "fix_result",
    "fix_measurement",
]

# (PR, pytest selector, parent revision, fix revision).  Keep in step with the
# table in docs/2026-12-03-manual-regression-benchmark.md.  A fix revision of None
# measures the working tree, for a fix whose own commit cannot name its SHA.
WORKING_TREE = "working tree"
COMPARISONS = [
    ("4", "test_input_handling", "ef67825", "2c5b006"),
    ("5", "test_template_placement", "f0645fe", "bdf98bc"),
    ("6", "test_relaxed_handedness", "bdf98bc", "d0099f5"),
    ("8", "test_copy_minimum", "2b0fe80", "0b3ac2d"),
    ("10", "test_minimizer", "0b3ac2d", "62ada07"),
    ("15", "test_link_geometry", "62ada07", "17aea73"),
    ("16", "test_chain_relaxation", "17aea73", "310ce94"),
    ("19", "test_zero_direction", "310ce94", "8acdc9b"),
    ("20", "test_nonstandard_peptide_links", "8acdc9b", "a82bf59"),
    ("21", "test_distribution", "a82bf59", "600f491"),
]


def measurements(output):
    """Return the printed lines, without pytest section headers or tracebacks."""
    lines = []
    traceback = False
    for line in output.splitlines():
        if line.startswith("Traceback ("):
            traceback = True
        elif traceback:
            # A traceback ends with its first unindented line, the exception.
            traceback = line.startswith(" ")
        elif line.strip() and not line.startswith("---"):
            lines.append(line)
    return lines


def run(selector, revision):
    """Return {case: (result, measurement)} for one benchmark run."""
    with tempfile.TemporaryDirectory() as tmp:
        report = Path(tmp) / "report.xml"
        env = dict(
            os.environ,
            PYTEST_ADDOPTS=shlex.join(
                [
                    "-k",
                    selector,
                    f"--junitxml={report}",
                    "-o",
                    "junit_logging=system-out",
                ]
            ),
        )
        completed = subprocess.run(
            ["bash", "devtools/run_regression_benchmark.sh", *filter(None, [revision])],
            cwd=REPO,
            env=env,
            stdout=subprocess.DEVNULL,
            check=False,
        )
        if completed.returncode not in (0, 1):
            sys.exit(
                f"{selector} on {revision or WORKING_TREE}: pytest exited {completed.returncode}"
            )
        if not report.exists():
            sys.exit(f"The benchmark on {revision or WORKING_TREE} wrote no report")
        results = {}
        for case in ET.parse(report).iter("testcase"):
            problem = case.find("failure")
            if problem is None:
                problem = case.find("error")
                if (
                    problem is not None
                    and problem.get("message") == "collection failure"
                ):
                    sys.exit(
                        f"Collection failed for {selector} on {revision or WORKING_TREE}"
                    )
            printed = measurements(case.findtext("system-out") or "")
            skipped = case.find("skipped")
            if problem is not None:
                status = "fail"
                if not printed:
                    printed = (problem.get("message") or "").splitlines()[:1]
            elif skipped is not None:
                status = "xfail" if skipped.get("type") == "pytest.xfail" else "skipped"
                if reason := skipped.get("message"):
                    printed.append(reason)
            else:
                status = "pass"
            prop = case.find("properties/property[@name='benchmark_nodeid']")
            nodeid = prop.get("value") if prop is not None else None
            if not nodeid or nodeid in results:
                sys.exit(
                    f"Missing or duplicate case identity for {selector}: {nodeid!r}"
                )
            results[nodeid] = status, " | ".join(printed)
        if not results:
            sys.exit(f"No cases collected for {selector} on {revision or WORKING_TREE}")
        return results


def main(selected):
    try:
        with FileLock(str(OUTPUT) + ".lock", timeout=0):
            refresh(selected)
    except Timeout as exc:
        raise SystemExit(f"A history refresh is already running for {OUTPUT}") from exc


def refresh(selected):
    previous = []
    known = {pr for pr, *_ in COMPARISONS}
    if selected - known:
        sys.exit(f"Unknown comparisons: {', '.join(sorted(selected - known))}")
    if selected and selected != known:
        if not OUTPUT.exists():
            sys.exit(
                "A partial refresh needs existing history. Run a full refresh first."
            )
        with OUTPUT.open(newline="") as file:
            previous = list(csv.DictReader(file))
        recorded = {row["pr"] for row in previous}
        if (known - selected) - recorded or recorded - known:
            sys.exit(
                "Existing comparisons differ from the partial refresh. Run a full refresh first."
            )
    # Each run extracts its own source and writes its own report, so they can overlap.
    with ThreadPoolExecutor() as pool:
        jobs = {
            (selector, revision): pool.submit(run, selector, revision)
            for pr, selector, parent, fix in COMPARISONS
            if not selected or pr in selected
            for revision in (parent, fix)
        }
    rows = []
    for pr, selector, parent, fix in COMPARISONS:
        if selected and pr not in selected:
            rows += [row for row in previous if row["pr"] == pr]
            continue
        before = jobs[selector, parent].result()
        after = jobs[selector, fix].result()
        if before.keys() != after.keys():
            sys.exit(f"PR #{pr}: {selector} selected different cases on each revision")
        for case, fixed in after.items():
            if fixed[0] in ("skipped", "xfail"):
                print(
                    f"PR #{pr}: {case} unverified on fix ({fixed[0]}): {fixed[1]}",
                    file=sys.stderr,
                )
            values = (pr, case, parent, *before[case], fix or WORKING_TREE, *fixed)
            rows.append(dict(zip(FIELDS, values, strict=True)))
    with tempfile.TemporaryDirectory(dir=OUTPUT.parent, prefix=".history-") as tmp:
        staged = Path(tmp) / OUTPUT.name
        with staged.open("w", newline="") as file:
            writer = csv.DictWriter(file, FIELDS, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        staged.replace(OUTPUT)


if __name__ == "__main__":
    main(set(sys.argv[1:]))
