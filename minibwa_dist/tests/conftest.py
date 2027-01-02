"""Synthetic git repositories for testing the stack engine.

Test data is generated, never committed — see the project conventions.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from minibwa_dist.manifest import FEATURES_DIR, WITHDRAWN_FILE


def run(repo: Path, *args: str) -> str:
    """Run a git command in `repo` and return stdout."""
    result = subprocess.run(["git", *args], cwd=repo, capture_output=True, text=True, check=True)
    return result.stdout.strip()


def commit_file(repo: Path, name: str, content: str, message: str) -> str:
    """Write `name`, commit it, and return the new commit sha."""
    (repo / name).write_text(content)
    run(repo, "add", name)
    run(repo, "-c", "commit.gpgsign=false", "commit", "-m", message)
    return run(repo, "rev-parse", "HEAD")


SETTINGS = (
    'output = "identical"\nsummary = "about {name}"\nupstream = {{ status = "unsubmitted" }}\n'
)


def benchmark_file(commit: str) -> str:
    """The text of a benchmark file measured on `commit`."""
    return (
        f'measured = 2027-01-15\ncommit = "{commit}"\nsetup = "hg38, -t 16"\n'
        'columns = ["reads", "arm64"]\nrows = [["WGS", "1.73x"]]\n'
    )


def add(repo: Path, feature: str, files: dict[str, str], subject: str = "") -> str:
    """Commit `files` as part of `feature`, with its settings file if it has none yet."""
    settings = f"{FEATURES_DIR}/{feature}.toml"
    if not (repo / settings).exists():
        files = {settings: SETTINGS.format(name=feature), **files}
    for name, content in files.items():
        (repo / name).parent.mkdir(parents=True, exist_ok=True)
        (repo / name).write_text(content)
        run(repo, "add", name)
    message = f"{subject or 'change ' + feature}\n\nFeature: {feature}"
    run(repo, "-c", "commit.gpgsign=false", "commit", "-q", "-m", message)
    return run(repo, "rev-parse", "HEAD")


def stub_aligner(path: Path, sam: str) -> Path:
    """A `minibwa` stand-in: `index` succeeds, `map` prints `sam` plus a flag line.

    The comparison step -- the single property the gates exist for -- is
    unreachable without two aligners. It does not need two *real* ones.

    The trailing flag line makes output vary with the flags, which a real
    aligner's does and `gates._modes_are_distinct` requires: a stub that ignored
    its flags would look like a list of no-op modes and fail that gate. It is a
    plain record line, not `@CO`, so the digest counts it.

    It echoes only the DASHED arguments and a positional count, never the paths.
    Stock and candidate run in different workdirs, so echoing `"$*"` would make
    every mode differ between them and fail identity over a path difference.

    Lives here because two test modules need it and the script is subtle enough
    that two copies would drift.
    """
    path.write_text(
        '#!/bin/sh\nif [ "$1" = "index" ]; then exit 0; fi\ncat <<\'SAM\'\n'
        + sam
        + "SAM\n"
        + 'flags=""; n=0\n'
        'for a in "$@"; do case "$a" in -*) flags="$flags $a" ;; *) n=$((n+1)) ;; esac; done\n'
        'printf \'mode\\t%s\\t%s\\n\' "$flags" "$n"\n'
    )
    path.chmod(0o755)
    return path


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    """An initialised repo on `master` with a two-line base file."""
    path = tmp_path / "repo"
    path.mkdir()
    run(path, "init", "-q", "-b", "master")
    run(path, "config", "user.email", "test@example.com")
    run(path, "config", "user.name", "Test")
    run(path, "config", "maintenance.auto", "false")  # else commits leave a `gc` running
    commit_file(path, "src.c", "line1\nline2\n", "base")
    return path


@pytest.fixture
def stack(repo: Path) -> Path:
    """`master`, with `tooling`, `one` (one.c) and `two` (two.c) on branch `stack`."""
    commit_file(repo, "minibwa.h", '#define MB_VERSION "0.7-r1"\n', "version")
    commit_file(repo, "README.md", "# minibwa\n\nUpstream prose.\n", "readme")
    run(repo, "checkout", "-q", "-b", "stack")
    add(repo, "tooling", {WITHDRAWN_FILE: ""})
    add(repo, "one", {"one.c": "a\nb\nc\n"})
    add(repo, "two", {"two.c": "x\n"})
    return repo
