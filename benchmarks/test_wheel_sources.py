"""Check the packaging snapshot against the Git working tree."""

import os
import subprocess

import pytest

from benchmarks.test_distribution import copy_working_tree


@pytest.fixture(scope="module")
def staged(tmp_path_factory):
    repo = tmp_path_factory.mktemp("repo")
    destination = tmp_path_factory.mktemp("staged")
    subprocess.run(["git", "init", "-q"], cwd=repo, check=True)
    (repo / ".gitignore").write_text(".venv/\nbuild/\n*.egg-info/\n")
    for name in ("LICENSE", "setup.py", "removed.txt", "renamed.txt"):
        (repo / name).write_text("committed input")
    subprocess.run(["git", "add", "--", "."], cwd=repo, check=True)
    (repo / "LICENSE").write_text("edited license")
    (repo / "removed.txt").unlink()
    (repo / "renamed.txt").rename(repo / "new name.txt")
    for name in (
        "pyproject.toml",
        "extra/__init__.py",
        "extra/data with space.txt",
        ".venv/config",
        "build/stale.whl",
        "stale.egg-info/PKG-INFO",
    ):
        path = repo / name
        path.parent.mkdir(exist_ok=True)
        path.write_text(name)
    (repo / "license-link").symlink_to("LICENSE")
    copy_working_tree(repo, destination)
    return destination


@pytest.mark.parametrize(
    "name,contents",
    [
        ("LICENSE", "edited license"),
        ("setup.py", "committed input"),
        ("removed.txt", None),
        ("renamed.txt", None),
        ("new name.txt", "committed input"),
        ("pyproject.toml", "pyproject.toml"),
        ("extra/__init__.py", "extra/__init__.py"),
        ("extra/data with space.txt", "extra/data with space.txt"),
        (".venv", None),
        ("build", None),
        ("stale.egg-info", None),
        (".git", None),
    ],
)
def test_packaging_snapshot(staged, name, contents):
    target = staged / name
    if contents is None:
        assert not target.exists()
    else:
        assert target.read_text() == contents


def test_packaging_symlink(staged):
    assert (staged / "license-link").is_symlink()
    assert os.readlink(staged / "license-link") == "LICENSE"
