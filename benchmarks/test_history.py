"""Regression cases for the historical comparison writer."""

import csv
import shlex
import subprocess
from pathlib import Path

import pytest

from devtools import historical_regressions as history


def junit_case(name="test_sample", outcome=""):
    return f'<testcase classname="benchmarks.test_sample" name="{name}">{outcome}</testcase>'


@pytest.fixture
def history_file(tmp_path, monkeypatch):
    output = tmp_path / "history.csv"
    monkeypatch.setattr(history, "OUTPUT", output)
    monkeypatch.setattr(history, "COMPARISONS", [("1", "sample", "before", "after")])
    with output.open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(history.FIELDS)
        writer.writerow(
            ("1", "test_sample", "before", "fail", "old", "after", "pass", "old")
        )
    return output


def junit_run(monkeypatch, before, after=None):
    """Substitute only the child process boundary. Exercise the real XML and CSV paths."""

    def run(command, *, env, **kwargs):
        code, cases = after if after is not None and command[-1] == "after" else before
        opts = shlex.split(env["PYTEST_ADDOPTS"])
        report = next(
            arg.split("=", 1)[1] for arg in opts if arg.startswith("--junitxml=")
        )
        if cases is not None:
            Path(report).write_text(
                f"<testsuites><testsuite>{cases}</testsuite></testsuites>"
            )
        return subprocess.CompletedProcess(command, code)

    monkeypatch.setattr(subprocess, "run", run)


@pytest.mark.parametrize(
    "before,after",
    [
        ((5, ""), None),
        ((0, ""), None),
        ((1, ""), None),
        ((2, junit_case()), None),
        ((3, junit_case()), None),
        ((4, junit_case()), None),
        ((5, junit_case()), None),
        ((1, junit_case(outcome='<error message="collection failure"/>')), None),
        ((0, None), None),
        ((0, junit_case()), (0, junit_case("test_other"))),
        ((0, junit_case()), (5, "")),
    ],
)
def test_incomplete_comparison(history_file, monkeypatch, before, after):
    original = history_file.read_bytes()
    junit_run(monkeypatch, before, after)
    with pytest.raises(SystemExit):
        history.main({"1"})
    assert history_file.read_bytes() == original


def test_ordinary_parent_failure(history_file, monkeypatch):
    junit_run(
        monkeypatch,
        (1, junit_case(outcome='<failure message="bad repair"/>')),
        (0, junit_case()),
    )
    history.main({"1"})
    with history_file.open() as file:
        (row,) = csv.DictReader(file)
    assert (row["parent_result"], row["parent_measurement"], row["fix_result"]) == (
        "fail",
        "bad repair",
        "pass",
    )


@pytest.mark.parametrize("problem", ["unknown", "absent", "missing-group"])
def test_incomplete_partial_history(history_file, monkeypatch, problem):
    monkeypatch.setattr(
        history, "COMPARISONS", [*history.COMPARISONS, ("2", "other", "old", "new")]
    )
    selected = {"1"}
    if problem == "absent":
        history_file.unlink()
    if problem == "unknown":
        selected = {"999"}
    before = history_file.read_bytes() if history_file.exists() else None
    junit_run(monkeypatch, (0, junit_case()))
    with pytest.raises(SystemExit):
        history.main(selected)
    assert (history_file.read_bytes() if history_file.exists() else None) == before


@pytest.mark.parametrize("side", ["parent", "fix"])
@pytest.mark.parametrize(
    ("kind", "status"),
    [("pytest.skip", "skipped"), ("pytest.xfail", "xfail"), ("", "skipped")],
)
@pytest.mark.parametrize("printed", ["", "partial measurement"])
def test_unverified_result(
    history_file, monkeypatch, capsys, kind, status, side, printed
):
    skipped = junit_case(
        outcome=f'<skipped type="{kind}" message="reason"/><system-out>{printed}</system-out>'
    )
    parent, fixed = (
        (skipped, junit_case()) if side == "parent" else (junit_case(), skipped)
    )
    junit_run(monkeypatch, (0, parent), (0, fixed))
    history.main({"1"})
    with history_file.open() as file:
        (row,) = csv.DictReader(file)
    assert row[f"{side}_result"] == status
    assert "reason" in row[f"{side}_measurement"]
    assert printed in row[f"{side}_measurement"]
    assert ("unverified" in capsys.readouterr().err) == (side == "fix")
