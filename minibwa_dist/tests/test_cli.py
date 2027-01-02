"""The command-line seam: arguments in, JSON and exit codes out."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from minibwa_dist.bench import BENCH_DIR
from minibwa_dist.cli import EXIT_CONFLICT, EXIT_STALE, main
from minibwa_dist.manifest import FEATURES_DIR, WITHDRAWN_FILE
from minibwa_dist.tests.conftest import add, benchmark_file, commit_file, run, stub_aligner

SAM = "@HD\tVN:1.6\nr1\t0\tchrM\t1\t60\t5M\n"


def candidate(repo: Path, *extra: str) -> int:
    return main(
        ["--repo", str(repo), "candidate", "--upstream", "master", "--current", "stack", *extra]
    )


def test_candidate_prints_what_to_gate_and_writes_the_report(
    stack: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    assert candidate(stack, "--report", str(tmp_path / "r.md")) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["status"] == "ready"
    assert out["source"] == run(stack, "rev-parse", "stack")
    assert out["head"][:7] in (tmp_path / "r.md").read_text()

    assert candidate(stack, "--dist", out["head"]) == 0
    assert json.loads(capsys.readouterr().out) == {"status": "unchanged"}


def test_candidate_marks_a_stack_resolved_by_hand_for_review(
    stack: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    assert candidate(stack, "--proposed", "stack^") == 0
    assert json.loads(capsys.readouterr().out)["status"] == "review"


def test_candidate_reports_a_conflict_with_its_own_exit_code(
    stack: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    sha = run(stack, "rev-parse", "stack^")
    run(stack, "checkout", "-q", "master")
    commit_file(stack, "one.c", "theirs\n", "upstream moves")
    assert candidate(stack) == EXIT_CONFLICT
    assert json.loads(capsys.readouterr().out) == {
        "status": "conflict",
        "feature": "one",
        "commit": sha,
        "files": ["one.c"],
    }


def test_publish_tags_the_build_and_reports_a_stale_candidate(
    stack: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    fork = tmp_path / "fork.git"
    run(tmp_path, "init", "-q", "--bare", str(fork))
    run(stack, "push", "-q", str(fork), "stack:refs/heads/feature-stack")
    candidate(stack)
    head = json.loads(capsys.readouterr().out)["head"]
    argv = ["--repo", str(stack), "publish", "--remote", str(fork), "--candidate", head]
    assert main(argv) == 0
    assert re.fullmatch(rf"published/\d{{4}}-\d\d-\d\d-{head[:7]}", run(fork, "tag"))

    add(stack, "two", {"two.c": "y\n"})
    run(stack, "push", "-q", str(fork), "stack:refs/heads/feature-stack")
    assert main(argv) == EXIT_STALE


def test_check_passes_a_good_pr_and_names_the_problem_with_a_bad_one(
    stack: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    run(stack, "checkout", "-q", "-b", "pr")
    add(stack, "three", {"three.c": "1\n"})
    argv = ["--repo", str(stack), "check", "--upstream", "master", "--current", "stack"]
    assert main([*argv, "--head", "pr"]) == 0
    assert main([*argv, "--head", "stack"]) == 1
    assert "ERROR: the PR has 0 commits" in capsys.readouterr().err


def test_check_without_a_pr_checks_the_stack_itself(
    stack: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    argv = ["--repo", str(stack), "check", "--upstream", "master", "--current", "stack"]
    assert main(argv) == 0
    assert "well-formed stack of 3 features" in capsys.readouterr().out
    commit_file(stack, "z.c", "z\n", "merged with the trailer lost")
    assert main(argv) == 1
    assert "has 0 'Feature:' trailers" in capsys.readouterr().err


def test_a_drop_that_others_block_is_not_reported_as_a_conflict_with_upstream(
    stack: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    add(stack, "three", {"two.c": "y\n"})
    assert candidate(stack, "--drop", "two") == 1
    out, err = capsys.readouterr()
    assert out == "" and err.startswith("ERROR: cannot drop 'two': 'three'")


@pytest.fixture
def checkout(tmp_path: Path) -> Path:
    """A built checkout: settings for `a` and `b`, the fixtures, and a stub aligner."""
    root = tmp_path / "checkout"
    (root / FEATURES_DIR).mkdir(parents=True)
    (root / "test").mkdir()
    for name, upstream in (("a", 'status = "open", pr = 20'), ("b", 'status = "unsubmitted"')):
        (root / FEATURES_DIR / f"{name}.toml").write_text(
            f'output = "identical"\nsummary = "about {name}"\nupstream = {{ {upstream} }}\n'
        )
    (root / WITHDRAWN_FILE).write_text("")
    for name in ("chrM-human.fa.gz", "chrM-read_1.fa.gz", "chrM-read_2.fa.gz"):
        (root / "test" / name).write_bytes(b"")
    stub_aligner(root / "minibwa", SAM)
    return root


@pytest.mark.parametrize(("mapq", "expected"), [("60", 0), ("42", 1)])
def test_gates_exit_code_follows_the_verdicts(
    checkout: Path, tmp_path: Path, mapq: str, expected: int, capsys: pytest.CaptureFixture[str]
) -> None:
    stock = stub_aligner(tmp_path / "stock", SAM.replace("\t60\t", f"\t{mapq}\t"))
    argv = ["--repo", str(checkout), "gates", "--stock", str(stock)]
    assert main([*argv, "--workdir", str(tmp_path / "w")]) == expected
    assert ("FAIL" in capsys.readouterr().out) == bool(expected)


def test_reconcile_reports_stale_statuses_and_nominations(
    checkout: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    assert main(["--repo", str(checkout), "upstream-prs"]) == 0
    assert capsys.readouterr().out == "20\n"
    states = tmp_path / "prs.json"
    states.write_text('{"20": "merged"}')
    assert main(["--repo", str(checkout), "reconcile", "--pr-states", str(states)]) == 0
    assert json.loads(capsys.readouterr().out) == {
        "changes": [{"feature": "a", "old": "open", "new": "merged"}],
        "nominations": ["b"],
    }


def test_notes_hold_the_release_numbers_and_the_features_in_build_order(
    stack: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    numbers = benchmark_file(run(stack, "rev-parse", "HEAD"))
    add(stack, "tooling", {f"{BENCH_DIR}/0.7-nh13.1.toml": numbers})
    (stack / "dist-manifest.json").write_text('{"features": ["tooling", "two", "one"]}')
    (tmp_path / "up.md").write_text("upstream's notes")
    argv = ["--repo", str(stack), "notes", "--upstream-notes", str(tmp_path / "up.md")]
    argv += ["--upstream-tag", "v0.7", "--version"]
    assert main([*argv, "0.7-nh13.1"]) == 0
    out = capsys.readouterr().out
    assert "upstream's notes" in out and "1.73x" in out
    assert out.index("`two`") < out.index("`one`")
    assert main([*argv, "0.7-nh13.2"]) == 1
    capsys.readouterr()
    add(stack, "one", {"one.c": "changed\n"})
    assert main([*argv, "0.7-nh13.1"]) == 1
    assert "changed since: one.c" in capsys.readouterr().err


def test_check_bench_passes_only_a_release_that_was_measured(
    stack: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    numbers = benchmark_file(run(stack, "rev-parse", "HEAD"))
    add(stack, "tooling", {f"{BENCH_DIR}/0.7-nh13.1.toml": numbers})
    argv = ["--repo", str(stack), "check-bench", "--version"]
    assert main([*argv, "0.7-nh13.1"]) == 0
    assert main([*argv, "0.7-nh13.2"]) == 1
    assert "ERROR: no benchmark numbers for 0.7-nh13.2" in capsys.readouterr().err
    add(stack, "one", {"one.c": "changed\n"})
    assert main([*argv, "0.7-nh13.1"]) == 1
    assert "changed since: one.c" in capsys.readouterr().err


def test_stamp_and_upstream_version(repo: Path, capsys: pytest.CaptureFixture[str]) -> None:
    commit_file(repo, "minibwa.h", '#define MB_VERSION "0.7-r427-dirty"\n', "r427")
    assert main(["--repo", str(repo), "stamp", "--version", "0.7-r427-nh13.1"]) == 0
    assert (repo / "minibwa.h").read_text() == '#define MB_VERSION "0.7-r427-nh13.1"\n'
    argv = ["--repo", str(repo), "upstream-version", "--rev", "HEAD", "--nearest-tag"]
    assert main([*argv, "v0.7"]) == 0
    assert capsys.readouterr().out == "0.7-r427\n"
    assert main([*argv, "v0.6"]) == 1


def test_an_expected_failure_is_one_line_not_a_traceback(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    (tmp_path / WITHDRAWN_FILE).parent.mkdir()
    (tmp_path / WITHDRAWN_FILE).write_text("nonsense")
    assert main(["--repo", str(tmp_path), "upstream-prs"]) == 1
    assert capsys.readouterr().err.startswith("ERROR: withdrawn.toml: not valid TOML")
