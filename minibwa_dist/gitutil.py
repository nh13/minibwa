"""A thin, testable wrapper around the git CLI."""

from __future__ import annotations

import os
import subprocess
from collections.abc import Mapping
from pathlib import Path


class GitError(subprocess.CalledProcessError):
    """A git command that failed, carrying git's own explanation.

    `subprocess.CalledProcessError` renders as the argv and the exit status and
    nothing else. With `capture_output=True` the reason git actually gave is
    captured into `stderr` and then never shown, so an unattended run files an
    issue pointing at a log that names a command but not a cause. Subclassing
    keeps every `except subprocess.CalledProcessError` working.
    """

    def __str__(self) -> str:
        detail = (self.stderr or "").strip()
        return f"{super().__str__()}\n{detail}" if detail else super().__str__()


def git(
    repo: Path,
    *args: str,
    check: bool = True,
    env: Mapping[str, str] | None = None,
    stdin: str | None = None,
) -> subprocess.CompletedProcess[str]:
    """Run `git *args` in `repo`, capturing output as text.

    `env` is added to the inherited environment; `stdin` is fed to the command.

    Text passes through unchanged, whatever its encoding or line endings, so a file or
    message read here and written back is still the same bytes.
    """
    result = subprocess.run(
        ["git", *args],
        cwd=repo,
        capture_output=True,
        env={**os.environ, **env} if env else None,
        input=None if stdin is None else stdin.encode(errors="surrogateescape"),
    )
    out, err = (s.decode(errors="surrogateescape") for s in (result.stdout, result.stderr))
    if check and result.returncode != 0:
        raise GitError(result.returncode, result.args, out, err)
    return subprocess.CompletedProcess(result.args, result.returncode, out, err)


def git_ok(repo: Path, *args: str) -> bool:
    """True when `git *args` exits zero."""
    return git(repo, *args, check=False).returncode == 0


def stdout(repo: Path, *args: str) -> str:
    """Stripped stdout of a successful git command."""
    return git(repo, *args).stdout.strip()


def resolve(repo: Path, rev: str) -> str:
    """The full sha of the commit `rev` names."""
    return stdout(repo, "rev-parse", f"{rev}^{{commit}}")


def blob(repo: Path, rev: str, path: str) -> str:
    """The text of `path` at `rev`, exactly as stored."""
    return git(repo, "show", f"{rev}:{path}").stdout
