"""Benchmark files: what they hold, and that they describe the build being released."""

from __future__ import annotations

from datetime import date
from pathlib import Path

import pytest

from minibwa_dist.bench import (
    BENCH_DIR,
    BenchError,
    check_measured,
    load_benchmarks,
    parse_benchmark,
)
from minibwa_dist.manifest import ManifestError
from minibwa_dist.tests.conftest import add, benchmark_file, run

VERSION = "0.7-r1-nh13.1"
TEXT = benchmark_file("a" * 40)


def test_a_benchmark_is_read() -> None:
    b = parse_benchmark(VERSION, TEXT)
    assert (b.version, b.measured, b.commit) == (VERSION, date(2027, 1, 15), "a" * 40)
    assert b.columns == ("reads", "arm64")
    assert b.rows == (("WGS", "1.73x"),)
    split = parse_benchmark(VERSION, TEXT.replace('"1.73x"', '"""1.73x\nfaster"""'))
    assert split.rows == (("WGS", "1.73x faster"),), "a line break would split the table row"


@pytest.mark.parametrize(
    ("text", "message"),
    [
        (TEXT.replace("2027-01-15", '"2027-01-15"'), "'measured' must be a date"),
        (TEXT.replace("2027-01-15", "2027-01-15T00:00:00"), "'measured' must be a date"),
        (TEXT.replace("a" * 40, "aaaaaaa"), "full sha"),
        (TEXT.replace('"WGS", ', ""), "row 1 has 1 cells, expected 2"),
        (TEXT.replace('[["WGS", "1.73x"]]', "[]"), "'rows' must be"),
        (TEXT.replace('"1.73x"', "1.73"), "row 1 must be a non-empty list of strings"),
        (TEXT.replace("setup", "set_up"), "unknown key.*: set_up"),
    ],
)
def test_a_bad_benchmark_is_refused(text: str, message: str) -> None:
    with pytest.raises(ManifestError, match=message):
        parse_benchmark(VERSION, text)


@pytest.mark.parametrize("name", ["0.7", "v0.7-nh13.1", "0.7-r429-nh13.dev", "template"])
def test_a_file_not_named_after_a_release_is_refused(name: str) -> None:
    with pytest.raises(BenchError, match="named <version>.toml"):
        parse_benchmark(name, TEXT)


def test_benchmarks_are_sorted_as_releases_not_as_text(stack: Path) -> None:
    order = [
        "0.7-nh13.2",
        "0.7-nh13.10",
        "0.7-r427-nh13.1",
        "0.7.1-nh13.1",
        "0.8-nh13.1",
        "0.10-nh13.1",
    ]
    add(stack, "tooling", {f"{BENCH_DIR}/{v}.toml": TEXT for v in order})
    assert [b.version for b in load_benchmarks(stack, "stack")] == order


def test_a_stray_file_is_refused(stack: Path) -> None:
    add(stack, "tooling", {f"{BENCH_DIR}/notes.md": "x\n"})
    with pytest.raises(BenchError, match="notes.md: only"):
        load_benchmarks(stack, "stack")


def _measure(stack: Path) -> str:
    """Commit numbers for the tip of `stack`, and return the tip that was measured."""
    measured = run(stack, "rev-parse", "stack")
    add(stack, "tooling", {f"{BENCH_DIR}/{VERSION}.toml": benchmark_file(measured)})
    return measured


def test_numbers_hold_when_only_the_version_docs_and_tests_changed(stack: Path) -> None:
    measured = _measure(stack)
    add(
        stack,
        "tooling",
        {
            "minibwa.h": '#define MB_VERSION "0.7-r1-nh13.dev+abc"\n',
            "README.md": "# new\n",
            "test/check.c": "int x;\n",
            "api-test/ex.c": "int x;\n",
        },
    )
    assert check_measured(stack, "stack", VERSION).commit == measured


@pytest.mark.parametrize(
    ("path", "text"),
    [
        ("one.c", "changed\n"),
        ("ksw2.h", "x\n"),
        ("b2idx.cpp", "x\n"),
        ("mimalloc/src/new.inc", "x\n"),
        ("Makefile", "all:\n"),
        ("minibwa.h", '#define MB_VERSION "0.7-r1"\n#define N 2\n'),
    ],
)
def test_numbers_measured_on_other_code_are_refused(stack: Path, path: str, text: str) -> None:
    _measure(stack)
    add(stack, "one", {path: text})
    with pytest.raises(BenchError, match=f"changed since: {path}. Measure again"):
        check_measured(stack, "stack", VERSION)


def test_a_measured_commit_that_is_not_in_the_clone_is_named(stack: Path) -> None:
    add(stack, "tooling", {f"{BENCH_DIR}/{VERSION}.toml": TEXT})
    with pytest.raises(BenchError, match=f"{VERSION}': 'commit' a+ is not in this clone"):
        check_measured(stack, "stack", VERSION)


def test_a_release_nobody_measured_is_refused(stack: Path) -> None:
    _measure(stack)
    with pytest.raises(BenchError, match="no benchmark numbers for 0.7-r1-nh13.2"):
        check_measured(stack, "stack", "0.7-r1-nh13.2")
