"""Read and rewrite the version string in `minibwa.h`.

`MB_VERSION` ends up in the `@PG VN:` tag of every SAM file, so setting it lets any
output be traced to the build that wrote it.
"""

from __future__ import annotations

import re
from pathlib import Path

from minibwa_dist.gitutil import blob

HEADER = "minibwa.h"

_MB_VERSION = re.compile(r'^#define MB_VERSION "([^"]+)"', re.M)
_UPSTREAM_VERSION = re.compile(r"^(\d+\.\d+)-r\d+$")


class VersionError(RuntimeError):
    """The header has no usable version."""


def read_version(header: str) -> str:
    """The MB_VERSION in the text of `minibwa.h`."""
    match = _MB_VERSION.search(header)
    if match is None:
        raise VersionError(f"MB_VERSION not found in {HEADER}")
    return match.group(1)


def replace_version(header: str, version: str) -> str:
    """The text of `minibwa.h` with MB_VERSION set to `version`."""
    read_version(header)
    # A callable, so that nothing in `version` is read as a replacement pattern.
    return _MB_VERSION.sub(lambda _: f'#define MB_VERSION "{version}"', header, count=1)


def dev_version(header: str, sha: str) -> str:
    """The version for an unreleased build of commit `sha`: `0.7-r427-nh13.dev+<sha>`.

    Looser than `upstream_version`: an unusual header should not fail a nightly run.
    """
    return f"{read_version(header).removesuffix('-dirty')}-nh13.dev+{sha[:7]}"


def upstream_version(repo: Path, rev: str, nearest_tag: str) -> str:
    """Upstream's own version at `rev`, e.g. `0.7-r427`, for an untagged release.

    `nearest_tag` guards the sort order. A build named `0.7-rNNN` must sort between
    `v0.7` and `v0.8`, which holds only while the header still names the latest tag.
    """
    version = read_version(blob(repo, rev, HEADER)).removesuffix("-dirty")
    shape = _UPSTREAM_VERSION.match(version)
    if shape is None:
        raise VersionError(f"MB_VERSION at {rev} is {version!r}, not <maj>.<min>-r<N>")
    if shape.group(1) != nearest_tag.removeprefix("v"):
        raise VersionError(
            f"MB_VERSION at {rev} is {version!r} but the nearest upstream tag is "
            f"{nearest_tag}; an untagged release named after it would mis-sort"
        )
    return version
