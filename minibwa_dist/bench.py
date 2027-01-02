"""Benchmark numbers, one file per release: `minibwa_dist/bench/<version>.toml`.

They are measured by hand, outside this repository, on the build about to be released.
`distro-release` refuses to tag a version that has no file, or whose file measured other
source code. The README shows the newest file, labelled with its version, from the next
publish on. That can be shortly before the release is tagged.
"""

from __future__ import annotations

import re
from collections.abc import Iterable
from dataclasses import dataclass
from datetime import date, datetime
from pathlib import Path

from minibwa_dist.gitutil import GitError, blob, resolve, stdout
from minibwa_dist.manifest import PACKAGE, ManifestError, known_keys, load_toml, required_text
from minibwa_dist.version import HEADER, replace_version

BENCH_DIR = f"{PACKAGE}/bench"

_VERSION = re.compile(r"(\d+)\.(\d+)(?:\.(\d+))?(?:-r(\d+))?-nh13\.(\d+)")
_SHA = re.compile(r"[0-9a-f]{40}")
_KEYS = frozenset({"measured", "commit", "setup", "columns", "rows"})
# What the binary is built from. minibwa.h is compared separately, because every build
# stamps its own version there.
_SOURCES = ("*.c", "*.h", "*.cpp", "Makefile", "mimalloc", ":!test", ":!api-test", f":!{HEADER}")


class BenchError(ManifestError):
    """A benchmark file is missing, malformed, or describes another build."""


@dataclass(frozen=True)
class Benchmark:
    """The numbers for one release, as a table ready to print."""

    version: str
    measured: date
    commit: str
    setup: str
    columns: tuple[str, ...]
    rows: tuple[tuple[str, ...], ...]

    @property
    def order(self) -> tuple[int, ...]:
        """Sorts as the release tags do: 0.7-nh13.2, 0.7-r427-nh13.1, 0.7.1-nh13.1, 0.8-nh13.1."""
        match = _VERSION.fullmatch(self.version)
        assert match is not None  # parse_benchmark() checked it
        return tuple(int(part or 0) for part in match.groups())


def _cells(value: object, where: str, width: int | None = None) -> tuple[str, ...]:
    if not isinstance(value, list) or not value or not all(isinstance(v, str) for v in value):
        raise BenchError(f"{where} must be a non-empty list of strings")
    if width is not None and len(value) != width:
        raise BenchError(f"{where} has {len(value)} cells, expected {width}")
    return tuple(" ".join(v.split()) for v in value)


def parse_benchmark(version: str, text: str) -> Benchmark:
    """Parse the file for release `version`, which has no leading 'v'."""
    where = f"benchmark '{version}'"
    if not _VERSION.fullmatch(version):
        raise BenchError(f"{where}: the file must be named <version>.toml, as 0.7-r429-nh13.1.toml")
    table = load_toml(text, where)
    known_keys(table, _KEYS, where)
    measured = table.get("measured")
    if not isinstance(measured, date) or isinstance(measured, datetime):
        raise BenchError(f"{where}: 'measured' must be a date, such as 2027-01-15 without quotes")
    commit = required_text(table, "commit", where)
    if not _SHA.fullmatch(commit):
        raise BenchError(f"{where}: 'commit' must be the full sha of the build that was measured")
    columns = _cells(table.get("columns"), f"{where}: 'columns'")
    rows = table.get("rows")
    if not isinstance(rows, list) or not rows:
        raise BenchError(f"{where}: 'rows' must be a non-empty list of rows")
    return Benchmark(
        version=version,
        measured=measured,
        commit=commit,
        setup=required_text(table, "setup", where),
        columns=columns,
        rows=tuple(_cells(r, f"{where}: row {i}", len(columns)) for i, r in enumerate(rows, 1)),
    )


def load_benchmarks(repo: Path, rev: str) -> tuple[Benchmark, ...]:
    """Every benchmark committed at `rev`, oldest release first."""
    listed = stdout(repo, "ls-tree", "-r", "--name-only", rev, "--", f"{BENCH_DIR}/").splitlines()
    found = []
    for path in listed:
        name = path.removeprefix(f"{BENCH_DIR}/")
        if not name.endswith(".toml"):
            raise BenchError(f"{path}: only <version>.toml files belong in {BENCH_DIR}")
        found.append(parse_benchmark(name.removesuffix(".toml"), blob(repo, rev, path)))
    return tuple(sorted(found, key=lambda b: b.order))


def find_benchmark(benchmarks: Iterable[Benchmark], version: str) -> Benchmark:
    """The numbers for release `version`. Raises `BenchError` if nobody measured it."""
    for benchmark in benchmarks:
        if benchmark.version == version:
            return benchmark
    raise BenchError(
        f"no benchmark numbers for {version}: measure it and add {BENCH_DIR}/{version}.toml, "
        "as described under Releases in minibwa_dist/README.md"
    )


def check_measured(repo: Path, rev: str, version: str) -> Benchmark:
    """The numbers for `version`, after checking that they describe the code at `rev`.

    Adding the file makes a new build, so the measured commit is never `rev` itself. What
    has to match is the code the binary is built from.
    """
    benchmark = find_benchmark(load_benchmarks(repo, rev), version)
    try:
        measured = resolve(repo, benchmark.commit)
    except GitError as exc:
        raise BenchError(
            f"benchmark '{version}': 'commit' {benchmark.commit} is not in this clone. Measure a "
            "commit that has been pushed"
        ) from exc
    changed = stdout(repo, "diff", "--name-only", measured, rev, "--", *_SOURCES).splitlines()
    headers = [replace_version(blob(repo, r, HEADER), "x") for r in (measured, rev)]
    if headers[0] != headers[1]:
        changed.append(HEADER)
    if changed:
        raise BenchError(
            f"the numbers for {version} were measured on {measured[:7]}, and the code has "
            f"changed since: {', '.join(sorted(changed))}. Measure again"
        )
    return benchmark
