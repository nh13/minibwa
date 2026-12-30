"""Reading and rewriting MB_VERSION."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import pytest

from minibwa_dist.tests.conftest import commit_file
from minibwa_dist.version import (
    VersionError,
    dev_version,
    read_version,
    replace_version,
    upstream_version,
)


def header(version: str) -> str:
    return f'#include <x.h>\n#define MB_VERSION "{version}"\nint y;\n'


def test_replace_changes_only_the_version_and_takes_it_literally() -> None:
    odd = r"0.7&\1/x"
    assert replace_version(header("0.7-r427-dirty"), odd) == header(odd)


@pytest.mark.parametrize("call", [read_version, lambda h: replace_version(h, "1")])
def test_a_header_without_a_version_is_refused(call: Callable[[str], str]) -> None:
    with pytest.raises(VersionError, match="not found"):
        call("int x;\n")


@pytest.mark.parametrize("stock", ["0.7-r427", "0.7-r427-dirty"])
def test_the_dev_version_keeps_the_upstream_revision(stock: str) -> None:
    assert dev_version(header(stock), "2d3e83b" + "0" * 33) == "0.7-r427-nh13.dev+2d3e83b"


def test_upstream_version_reads_the_given_commit(repo: Path) -> None:
    rev = commit_file(repo, "minibwa.h", header("0.7-r427-dirty"), "r427")
    commit_file(repo, "minibwa.h", header("0.7-r428"), "r428")
    assert upstream_version(repo, rev, "v0.7") == "0.7-r427"


@pytest.mark.parametrize(
    ("version", "tag", "message"),
    [("0.8-r427", "v0.7", "mis-sort"), ("0.7", "v0.7", "not <maj>.<min>-r<N>")],
)
def test_upstream_version_refuses_what_would_not_sort(
    repo: Path, version: str, tag: str, message: str
) -> None:
    commit_file(repo, "minibwa.h", header(version), "bump")
    with pytest.raises(VersionError, match=message):
        upstream_version(repo, "HEAD", tag)
