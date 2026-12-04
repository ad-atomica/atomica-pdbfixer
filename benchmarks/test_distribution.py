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

import pdbfixer


@pytest.fixture(scope="module")
def wheel(tmp_path_factory):
    """Build from the selected revision, outside the checkout, using the setup environment."""
    source = Path(pdbfixer.__file__).resolve().parents[1]
    build = tmp_path_factory.mktemp("wheel")
    for config in source.glob("setup.*"):
        shutil.copyfile(config, build / config.name)
    shutil.copytree(
        source / "pdbfixer",
        build / "pdbfixer",
        ignore=shutil.ignore_patterns("__pycache__"),
    )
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
            str(build),
        ],
        check=True,
    )
    (artifact,) = (build / "dist").glob("*.whl")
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
