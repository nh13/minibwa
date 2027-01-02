"""The feature stack: reading, checking, rebasing, dropping, folding."""

from __future__ import annotations

import subprocess
from collections.abc import Sequence
from dataclasses import replace
from pathlib import Path

import pytest

from minibwa_dist.manifest import FEATURES_DIR, ManifestError
from minibwa_dist.stack import (
    StackCommit,
    StackConflict,
    StackError,
    absorbed,
    check_pr,
    check_stack,
    drop,
    fold,
    missing_commits,
    read_stack,
    rebase,
)
from minibwa_dist.tests.conftest import add, commit_file, run


def commits(repo: Path) -> tuple[StackCommit, ...]:
    return read_stack(repo, "master", "stack")


def upstream_moves(repo: Path, name: str, content: str) -> tuple[StackCommit, ...]:
    """Commit to master, and return the stack as it was read before that."""
    before = commits(repo)
    run(repo, "checkout", "-q", "master")
    commit_file(repo, name, content, "upstream moves")
    return before


def features(stack: Sequence[StackCommit]) -> list[str]:
    return [c.feature for c in stack]


def show(repo: Path, tip: str, path: str) -> str:
    return run(repo, "show", f"{tip}:{path}")


def tree(repo: Path, tip: str) -> str:
    return run(repo, "rev-parse", f"{tip}^{{tree}}")


def test_read_stack_lists_commits_oldest_first(stack: Path) -> None:
    assert features(commits(stack)) == ["tooling", "one", "two"]


@pytest.mark.parametrize("body", ["no trailer", "Feature: one\nFeature: two"])
def test_read_stack_requires_exactly_one_trailer(stack: Path, body: str) -> None:
    commit_file(stack, "z.c", "z\n", f"subject\n\n{body}")
    with pytest.raises(StackError, match="trailers, expected 1"):
        commits(stack)


def test_read_stack_refuses_a_merge(stack: Path) -> None:
    run(stack, "checkout", "-q", "-b", "side", "stack^")
    add(stack, "one", {"s.c": "s\n"})
    run(stack, "checkout", "-q", "stack")
    run(stack, "-c", "commit.gpgsign=false", "merge", "--no-ff", "-m", "m", "side")
    with pytest.raises(StackError, match="is a merge"):
        commits(stack)


def test_read_stack_refuses_a_base_that_is_not_an_ancestor(stack: Path) -> None:
    run(stack, "checkout", "-q", "master")
    commit_file(stack, "src.c", "new\n", "upstream moves")
    with pytest.raises(StackError, match="not an ancestor"):
        commits(stack)


@pytest.mark.parametrize("name", ["../evil", "one/../../x"])
def test_read_stack_refuses_a_name_that_is_not_a_plain_file_name(stack: Path, name: str) -> None:
    commit_file(stack, "z.c", "z\n", f"subject\n\nFeature: {name}")
    with pytest.raises(StackError, match="invalid feature name"):
        commits(stack)


def test_check_stack_returns_the_manifest_in_stack_order(stack: Path) -> None:
    add(stack, "alpha", {"alpha.c": "1\n"})
    add(stack, "one", {"one.c": "a\nb\nC\n"})
    manifest = check_stack(stack, commits(stack))
    assert [f.name for f in manifest.features] == ["tooling", "one", "two", "alpha"]


def test_check_stack_refuses_a_commit_that_edits_another_features_settings(stack: Path) -> None:
    add(stack, "two", {f"{FEATURES_DIR}/one.toml": "x"})
    with pytest.raises(StackError, match="belongs to 'two' but changes .*one.toml"):
        check_stack(stack, commits(stack))


def test_check_stack_refuses_a_feature_without_settings(stack: Path) -> None:
    commit_file(stack, "z.c", "z\n", "no settings\n\nFeature: three")
    with pytest.raises(StackError, match="do not match: .*three.toml"):
        check_stack(stack, commits(stack))


def test_check_stack_refuses_an_empty_stack(repo: Path) -> None:
    with pytest.raises(StackError, match="empty"):
        check_stack(repo, ())


def test_absorbed_names_features_that_changed_only_their_settings(stack: Path) -> None:
    add(stack, "three", {})
    assert absorbed(stack, commits(stack)) == ("three",)


def test_missing_commits_survives_a_rebase_and_finds_a_lost_fix(stack: Path) -> None:
    add(stack, "one", {"one.c": "a\nb\nC\n"}, "fix one")
    before = upstream_moves(stack, "src.c", "new\n")
    moved = rebase(stack, before, "master")
    assert missing_commits(stack, before, moved) == ()
    # `one` itself is still there, so its name alone must not count as a match.
    assert missing_commits(stack, before, moved[:-1]) == (before[-1],)


def test_missing_commits_tells_same_named_commits_apart_by_date(stack: Path) -> None:
    for hour, text in enumerate(("1\n", "2\n")):
        add(stack, "three", {"three.c": text}, "same")
        date = f"--date=2026-01-01T0{hour}:00:00Z"
        run(stack, "commit", "-q", "--amend", "--no-edit", "--no-gpg-sign", date)
    current = commits(stack)
    assert missing_commits(stack, current, current[:-1]) == (current[-1],)


def test_rebase_moves_every_commit_and_keeps_authorship(stack: Path) -> None:
    run(stack, "commit", "-q", "--amend", "--no-edit", "--no-gpg-sign", "--author=Ann <ann@x.org>")
    before = upstream_moves(stack, "src.c", "line1\nnew\n")
    moved = rebase(stack, before, "master")

    head = moved[-1].sha
    assert moved == tuple(
        replace(new, origin=old.sha)
        for new, old in zip(read_stack(stack, "master", head), before, strict=True)
    )
    assert show(stack, head, "src.c") == "line1\nnew"
    fmt = "--format=%an <%ae>%n%ad%n%B"
    assert run(stack, "show", "-s", fmt, head) == run(stack, "show", "-s", fmt, "stack")


def test_rebase_onto_the_same_base_keeps_every_sha(stack: Path) -> None:
    assert rebase(stack, commits(stack), "master") == commits(stack)


def test_rebase_conflict_names_the_feature_and_files_and_moves_nothing(stack: Path) -> None:
    sha = add(stack, "three", {"src.c": "line1\nMINE\n"})
    before = upstream_moves(stack, "src.c", "line1\nUPSTREAM\n")

    with pytest.raises(StackConflict) as caught:
        rebase(stack, before, "master")

    assert (caught.value.feature, caught.value.files) == ("three", ("src.c",))
    assert (caught.value.commit, run(stack, "rev-parse", "stack")) == (sha, sha)
    assert run(stack, "status", "--porcelain") == ""


def test_a_conflict_after_a_fold_names_a_commit_people_can_find(stack: Path) -> None:
    sha = add(stack, "three", {"src.c": "line1\nMINE\n"})
    add(stack, "one", {"one.c": "a\nb\nC\n"})
    before = upstream_moves(stack, "src.c", "line1\nUPSTREAM\n")
    folded = fold(stack, before).commits
    assert folded[-1].sha != sha
    with pytest.raises(StackConflict) as caught:
        rebase(stack, folded, "master")
    assert caught.value.commit == sha


def test_rebase_keeps_a_feature_upstream_took_with_only_its_settings(stack: Path) -> None:
    moved = rebase(stack, upstream_moves(stack, "two.c", "x\n"), "master")
    assert absorbed(stack, moved) == ("two",)


def test_a_message_with_crlf_lines_survives_a_rebase(stack: Path) -> None:
    (stack / "message").write_bytes(b"subject\r\n\r\nbody\r\n\nFeature: two\n")
    run(stack, "commit", "-q", "--amend", "--no-gpg-sign", "--cleanup=verbatim", "-F", "message")
    (stack / "message").unlink()
    moved = rebase(stack, upstream_moves(stack, "src.c", "new\n"), "master")

    def raw(rev: str) -> bytes:
        cat = subprocess.run(["git", "cat-file", "commit", rev], cwd=stack, capture_output=True)
        return cat.stdout.partition(b"\n\n")[2]

    assert b"body\r\n" in raw("stack")
    assert raw(moved[-1].sha) == raw("stack")


def test_drop_removes_a_feature_with_its_fixes(stack: Path) -> None:
    add(stack, "one", {"extra.c": "e\n"})
    left = drop(stack, commits(stack), "one")
    assert features(left) == ["tooling", "two"]
    paths = run(stack, "ls-tree", "-r", "--name-only", left[-1].sha).split()
    assert not [path for path in paths if "one" in path or path == "extra.c"]


def test_drop_refuses_when_a_later_feature_needs_it(stack: Path) -> None:
    sha = add(stack, "three", {"one.c": "a\nB\nc\n"})
    message = rf"cannot drop 'one': 'three' \({sha[:7]}\) needs it in one.c"
    with pytest.raises(StackError, match=message) as caught:
        drop(stack, commits(stack), "one")
    # Not a conflict with upstream, which files an issue saying so.
    assert not isinstance(caught.value, StackConflict)


def test_drop_refuses_an_unknown_feature(stack: Path) -> None:
    with pytest.raises(StackError, match="belongs to 'nope'"):
        drop(stack, commits(stack), "nope")


def test_fold_squashes_fixes_and_keeps_the_tree(stack: Path) -> None:
    fixes = [
        add(stack, "one", {"one.c": "a\nb\nC\n"}, "fix one"),
        add(stack, "two", {"two.c": "x\ny\n"}),
    ]

    result = fold(stack, commits(stack))

    assert ([c.origin for c in result.folded], result.unfolded) == (fixes, ())
    assert features(result.commits) == ["tooling", "one", "two"]
    head = result.commits[-1].sha
    assert tree(stack, head) == tree(stack, "stack")
    assert show(stack, f"{head}^", "one.c") == "a\nb\nC"
    assert run(stack, "show", "-s", "--format=%s", f"{head}^") == "change one"


def test_fold_squashes_two_fixes_to_one_feature(stack: Path) -> None:
    add(stack, "one", {"one.c": "A\nb\nc\n"})
    add(stack, "one", {"one.c": "A\nb\nC\n"})
    result = fold(stack, commits(stack))
    assert len(result.folded) == 2
    assert features(result.commits) == ["tooling", "one", "two"]
    assert tree(stack, result.commits[-1].sha) == tree(stack, "stack")


def test_fold_leaves_a_conflicting_fix_and_still_folds_the_next(stack: Path) -> None:
    add(stack, "three", {"one.c": "a\nTHREE\nc\n"})
    stuck = add(stack, "one", {"one.c": "a\nFIXED\nc\n"})
    add(stack, "two", {"two.c": "x\ny\n"})

    result = fold(stack, commits(stack))

    assert features(result.folded) == ["two"]
    assert [(c.origin, c.feature) for c in result.unfolded] == [(stuck, "one")]
    assert features(result.commits) == ["tooling", "one", "two", "three", "one"]
    assert tree(stack, result.commits[-1].sha) == tree(stack, "stack")


def test_fold_leaves_a_fix_that_would_be_undone_without_a_conflict(stack: Path) -> None:
    """The fix puts back what `three` changed, so moved before `three` it does nothing."""
    add(stack, "three", {"one.c": "a\nB\nc\n"})
    fix = add(stack, "one", {"one.c": "a\nb\nc\n"})
    result = fold(stack, commits(stack))
    assert [c.origin for c in result.unfolded] == [fix]
    assert tree(stack, result.commits[-1].sha) == tree(stack, "stack")


def test_fold_with_nothing_to_do_changes_nothing(stack: Path) -> None:
    result = fold(stack, commits(stack))
    assert (result.commits, result.folded) == (commits(stack), ())


def pr(repo: Path, start: str = "stack") -> None:
    run(repo, "checkout", "-q", "-b", "pr", start)


def test_check_pr_accepts_a_new_feature_on_an_older_stack(stack: Path) -> None:
    pr(stack)
    sha = add(stack, "three", {"three.c": "1\n"})
    run(stack, "checkout", "-q", "stack")
    add(stack, "two", {"two.c": "y\n"})
    commit = check_pr(stack, "master", "stack", "pr")
    assert (commit.sha, commit.feature) == (sha, "three")


def test_check_pr_wants_exactly_one_commit(stack: Path) -> None:
    pr(stack)
    with pytest.raises(StackError, match="has 0 commits"):
        check_pr(stack, "master", "stack", "pr")
    add(stack, "one", {"one.c": "1\n"})
    add(stack, "one", {"one.c": "2\n"})
    with pytest.raises(StackError, match="has 2 commits"):
        check_pr(stack, "master", "stack", "pr")


def test_check_pr_refuses_a_conflict_with_the_current_stack(stack: Path) -> None:
    pr(stack)
    add(stack, "one", {"one.c": "PR\nb\nc\n"})
    run(stack, "checkout", "-q", "stack")
    add(stack, "one", {"one.c": "STACK\nb\nc\n"})
    with pytest.raises(StackConflict):
        check_pr(stack, "master", "stack", "pr")


def test_check_pr_refuses_a_malformed_result(stack: Path) -> None:
    pr(stack)
    commit_file(stack, "three.c", "1\n", "no settings\n\nFeature: three")
    with pytest.raises(StackError, match="do not match"):
        check_pr(stack, "master", "stack", "pr")


def test_check_pr_refuses_a_bad_benchmark_file(stack: Path) -> None:
    """Nothing else reads it before the sync, which would then fail every day."""
    pr(stack)
    add(stack, "one", {"minibwa_dist/bench/v0.7-nh13.1.toml": "x = 1\n"})
    with pytest.raises(ManifestError, match="must be named <version>.toml"):
        check_pr(stack, "master", "stack", "pr")


def test_check_pr_refuses_unrelated_history(stack: Path) -> None:
    run(stack, "checkout", "-q", "--orphan", "alien")
    run(stack, "-c", "commit.gpgsign=false", "commit", "-q", "-m", "x")
    with pytest.raises(StackError, match="shares no history"):
        check_pr(stack, "master", "stack", "alien")


def test_check_pr_explains_a_stack_rebased_since_the_pr_branched(stack: Path) -> None:
    pr(stack)
    add(stack, "three", {"three.c": "1\n"})
    moved = rebase(stack, upstream_moves(stack, "src.c", "new\n"), "master")
    run(stack, "branch", "-f", "stack", moved[-1].sha)
    with pytest.raises(StackError, match="has 4 commits .* rebased .*Updating a PR"):
        check_pr(stack, "master", "stack", "pr")
    # What the README says to do.
    run(stack, "checkout", "-q", "pr")
    run(
        stack,
        "-c",
        "commit.gpgsign=false",
        "rebase",
        "-q",
        "--no-update-refs",
        "--onto",
        "stack",
        "HEAD^",
    )
    assert check_pr(stack, "master", "stack", "pr").feature == "three"
