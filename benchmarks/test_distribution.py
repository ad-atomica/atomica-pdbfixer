import os
import shutil
import subprocess
import sys
from email.parser import BytesParser
from importlib.metadata import distributions
from pathlib import Path
from zipfile import ZipFile

import pytest
from packaging.specifiers import SpecifierSet
from packaging.utils import parse_wheel_filename
from packaging.version import Version


def copy_working_tree(repo, destination):
    """Stage current files, including uncommitted packaging inputs and deletions."""
    filenames = subprocess.check_output(
        [
            "git",
            "ls-files",
            "--cached",
            "--others",
            "--exclude-standard",
            "--deduplicate",
            "-z",
        ],
        cwd=repo,
    )
    for name in os.fsdecode(filenames).split("\0")[:-1]:
        source = repo / name
        if source.is_symlink() or source.is_file():
            target = destination / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, target, follow_symlinks=False)


@pytest.fixture(scope="module")
def packaging_source(tmp_path_factory):
    if archive := os.environ.get("PDBFIXER_BENCHMARK_ARCHIVE"):
        return Path(archive)
    source = tmp_path_factory.mktemp("source")
    copy_working_tree(Path(__file__).resolve().parents[1], source)
    return source


@pytest.fixture(scope="module")
def wheel(tmp_path_factory, packaging_source):
    """Build the selected source with the setup environment and retain its wheel."""
    dist = tmp_path_factory.mktemp("dist")
    subprocess.run(
        [
            "uv",
            "--quiet",
            "build",
            "--offline",
            "--no-build-isolation",
            "--wheel",
            "--python",
            sys.executable,
            # Pass the source as an argument, so uv resolves from the checkout as the
            # benchmark's working directory rather than from the temporary directory.
            "--out-dir",
            str(dist),
            str(packaging_source),
        ],
        check=True,
    )
    (artifact,) = dist.glob("*.whl")
    with ZipFile(artifact) as archive:
        (metadata,) = [
            n for n in archive.namelist() if n.endswith(".dist-info/METADATA")
        ]
        fields = BytesParser().parsebytes(archive.read(metadata))
    return artifact, fields["Name"], Version(str(fields["Version"]))


def test_distribution_identity(wheel):
    artifact, name, version = wheel
    filename = artifact.name
    wheel_name, wheel_version, _, _ = parse_wheel_filename(filename)
    print(f"Wheel {filename}, METADATA {name} {version}")
    assert wheel_name == name == "pdbfixer" and wheel_version == version
    assert version.local is not None
    assert version.local.split(".")[0] == "atomica"


def test_distribution_installed_metadata(wheel, tmp_path):
    artifact, _, version = wheel
    subprocess.run(
        [
            "uv",
            "--quiet",
            "pip",
            "install",
            "--offline",
            "--no-deps",
            "--target",
            str(tmp_path),
            "--python",
            sys.executable,
            str(artifact),
        ],
        check=True,
    )
    (installed,) = distributions(path=[str(tmp_path)])
    print(f"Installed {installed.metadata['Name']} {installed.version}")
    assert installed.metadata["Name"] == "pdbfixer"
    assert Version(installed.version) == version and version.local is not None


def test_distribution_resolver_precedence(wheel):
    _, _, version = wheel
    upstream = Version(version.public)
    print(f"Fork {version} sorts above upstream {upstream}: {version > upstream}")
    assert version > upstream


@pytest.mark.parametrize(
    ("requirement", "matches"),
    [
        ("=={public}", True),
        (">={public}", True),
        ("<={public}", True),
        (">{public}", False),
        ("~={public}", True),
        ("=={public}+other.1", False),
        ("==={public}", False),
    ],
)
def test_distribution_requirement(wheel, requirement, matches):
    _, _, version = wheel
    spec = SpecifierSet(requirement.format(public=version.public))
    print(f"{version} satisfies {spec}: {version in spec}")
    assert (version in spec) == matches


def test_distribution_license(wheel, packaging_source):
    artifact, _, _ = wheel
    with ZipFile(artifact) as archive:
        licenses = [
            p
            for p in archive.namelist()
            if ".dist-info/" in p and p.endswith("/LICENSE")
        ]
        (license_path,) = licenses
        observed = archive.read(license_path)
        print(f"Wheel license: {license_path} ({len(observed)} bytes)")
        assert observed == (packaging_source / "LICENSE").read_bytes()
