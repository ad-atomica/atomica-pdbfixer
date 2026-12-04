"""Regression cases for the historical comparison writer."""

import csv
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from devtools import historical_regressions as history


def junit_case(name="test_sample", outcome=""):
    return (
        f'<testcase classname="benchmarks.test_sample" name="{name}">'
        f'<properties><property name="benchmark_nodeid" value="benchmarks/test_sample.py::{name}"/></properties>'
        f"{outcome}</testcase>"
    )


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


def test_names_in_multiple_modules_and_classes(tmp_path, monkeypatch):
    """Use real pytest JUnit output for 12 cases with only two short names."""
    runner = tmp_path / "devtools"
    runner.mkdir()
    (runner / "run_regression_benchmark.sh").write_text(
        f"exec {shlex.quote(sys.executable)} -m pytest -q .\n"
    )
    hook = Path(__file__).with_name("conftest.py")
    if hook.exists():
        shutil.copyfile(hook, tmp_path / "conftest.py")
    expected = {}
    for module, passes in [("test_first", False), ("test_second", True)]:
        source = "import pytest\n"
        for scope in ("", "TestLeft", "TestRight"):
            indent = "    " if scope else ""
            if scope:
                source += f"class {scope}:\n"
            source += (
                f'{indent}@pytest.mark.parametrize("n", [1, 2], ids=["a.b", "c/d"])\n'
                f"{indent}def test_same({('self, ' if scope else '')}n):\n"
                f"{indent}    assert {passes}\n"
            )
            for param in ("a.b", "c/d"):
                nodeid = "::".join(
                    filter(None, [module + ".py", scope, f"test_same[{param}]"])
                )
                expected[nodeid] = "pass" if passes else "fail"
        (tmp_path / f"{module}.py").write_text(source)
    monkeypatch.setattr(history, "REPO", tmp_path)
    results = history.run("test_same", None)
    assert {key: value[0] for key, value in results.items()} == expected


@pytest.mark.parametrize("cases", [junit_case() * 2, '<testcase name="orphan"/>'])
def test_invalid_case_identity(history_file, monkeypatch, cases):
    original = history_file.read_bytes()
    junit_run(monkeypatch, (0, cases))
    with pytest.raises(SystemExit, match="case identity"):
        history.main({"1"})
    assert history_file.read_bytes() == original


@pytest.mark.parametrize(
    "selection", [set(), {"1"}, {"2"}], ids=["full", "same-pr", "other-pr"]
)
def test_overlapping_writers(history_file, monkeypatch, selection):
    comparisons = [*history.COMPARISONS, ("2", "other", "before", "after")]
    monkeypatch.setattr(history, "COMPARISONS", comparisons)
    with history_file.open("a", newline="") as file:
        csv.writer(file).writerow(
            ("2", "test_sample", "before", "fail", "old", "after", "pass", "old")
        )
    worker = """
import sys
from pathlib import Path
from devtools import historical_regressions as h
h.OUTPUT = Path(sys.argv[1])
h.COMPARISONS = [("1", "sample", "before", "after"), ("2", "other", "before", "after")]
def measure(selector, revision):
    if revision == "before":
        print("measuring", flush=True)
        assert sys.stdin.readline().strip() == "finish"
    return {"first.py::test_case": ("pass", "first writer")}
h.run = measure
h.main({"1"})
"""
    with subprocess.Popen(
        [sys.executable, "-c", worker, str(history_file)],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
        cwd=Path(__file__).resolve().parents[1],
    ) as process:
        try:
            assert process.stdout is not None
            assert process.stdout.readline().strip() == "measuring"
            original = history_file.read_bytes()
            junit_run(
                monkeypatch,
                (0, junit_case(outcome="<system-out>second writer</system-out>")),
            )
            with pytest.raises(SystemExit, match="already running"):
                history.main(selection)
            assert history_file.read_bytes() == original
        finally:
            process.communicate("finish\n", timeout=20)
        assert process.returncode == 0
    history.main({"2"})
    with history_file.open() as file:
        assert [r["fix_measurement"] for r in csv.DictReader(file)] == [
            "first writer",
            "second writer",
        ]


@pytest.mark.parametrize("initial", [True, False], ids=["existing", "first-run"])
@pytest.mark.parametrize("failure", ["serialize", "replace"])
def test_interrupted_publication(history_file, monkeypatch, initial, failure):
    if not initial:
        history_file.unlink()
    original = history_file.read_bytes() if initial else None
    junit_run(monkeypatch, (0, junit_case()))

    def partial(writer, rows):
        writer.writerow(rows[0])
        raise OSError("interrupted write")

    def stopped(*args):
        raise OSError("interrupted rename")

    with monkeypatch.context() as patch:
        if failure == "serialize":
            patch.setattr(csv.DictWriter, "writerows", partial)
        else:
            patch.setattr(Path, "replace", stopped)
        with pytest.raises(OSError, match="interrupted"):
            history.main(set())
    assert (history_file.read_bytes() if history_file.exists() else None) == original
    history.main(set())
    with history_file.open() as file:
        assert [r["fix_result"] for r in csv.DictReader(file)] == ["pass"]
