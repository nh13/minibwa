"""Building a candidate and publishing it to a bare remote."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from minibwa_dist.bench import BENCH_DIR
from minibwa_dist.candidate import (
    _MAX_RANGE_DIFF,
    Candidate,
    PublishError,
    StaleCandidate,
    build,
    publish,
    report,
)
from minibwa_dist.render import ReadmeError
from minibwa_dist.stack import StackConflict
from minibwa_dist.tests.conftest import add, benchmark_file, commit_file, run


def built(repo: Path, **kwargs: str | None) -> Candidate:
    result = build(repo, "master", "stack", **{"dist": None, **kwargs})
    assert result is not None
    return result


def upstream_moves(repo: Path, name: str = "src.c", content: str = "new\n") -> str:
    run(repo, "checkout", "-q", "master")
    return commit_file(repo, name, content, "upstream moves")


def names(candidate: Candidate) -> list[str]:
    return [f.name for f in candidate.manifest.features]


def listed(candidate: Candidate, heading: str) -> list[str]:
    """The bullets under `heading` in the report."""
    _, _, rest = report(candidate).partition(f"**{heading}")
    return rest.split("\n\n")[1].splitlines() if rest else []


def test_a_candidate_is_the_stack_plus_one_generated_commit(stack: Path) -> None:
    c = built(stack)
    tip = run(stack, "rev-parse", "stack")
    assert (c.source, run(stack, "rev-parse", f"{c.head}^")) == (tip, tip)
    changed = run(stack, "diff", "--name-only", c.source, c.head).split()
    assert changed == ["FEATURES.md", "README.md", "dist-manifest.json", "minibwa.h"]
    assert json.loads(run(stack, "show", f"{c.head}:dist-manifest.json")) == {
        "base": run(stack, "rev-parse", "master"),
        "source": tip,
        "version": f"0.7-r1-nh13.dev+{tip[:7]}",
        "features": ["tooling", "one", "two"],
    }
    assert c.version in run(stack, "show", f"{c.head}:minibwa.h")
    readme = run(stack, "show", f"{c.head}:README.md")
    assert "plus 3 changes" in readme and "Upstream prose." in readme
    page = run(stack, "show", f"{c.head}:FEATURES.md")
    assert "about two." in page and f"minibwa/commit/{run(stack, 'rev-parse', 'master')}" in page
    assert not c.needs_review
    assert run(stack, "status", "--porcelain") == ""


def test_nothing_is_built_when_dist_is_already_this_build(stack: Path) -> None:
    head = built(stack).head
    assert build(stack, "master", "stack", head) is None
    add(stack, "two", {"two.c": "y\n"})
    assert build(stack, "master", "stack", head) is not None


def test_a_fix_stays_separate_until_upstream_moves(stack: Path) -> None:
    add(stack, "one", {"one.c": "a\nb\nC\n"})
    assert built(stack).source == run(stack, "rev-parse", "stack")


def test_an_upstream_change_folds_fixes_and_moves_the_stack(stack: Path) -> None:
    head = built(stack).head
    fix = add(stack, "one", {"one.c": "a\nb\nC\n"})
    base = upstream_moves(stack)
    c = built(stack, dist=head)
    assert c.base == base
    assert run(stack, "rev-list", "--count", f"{base}..{c.source}") == "3"
    assert run(stack, "show", f"{c.head}:one.c") == "a\nb\nC"
    assert run(stack, "show", f"{c.head}:src.c") == "new"
    assert listed(c, "Fixes folded into their feature.") == [f"- `one` {fix[:7]}"]


def test_a_conflict_with_upstream_is_raised(stack: Path) -> None:
    upstream_moves(stack, "one.c", "theirs\n")
    with pytest.raises(StackConflict) as caught:
        build(stack, "master", "stack", None)
    assert (caught.value.feature, caught.value.files) == ("one", ("one.c",))


def test_a_stack_resolved_by_hand_needs_review_and_names_what_it_lost(stack: Path) -> None:
    run(stack, "branch", "resolved", "stack^")
    lost = [run(stack, "rev-parse", "stack"), add(stack, "one", {"one.c": "A\n"}, "fix one")]
    c = built(stack, proposed="resolved")
    assert c.needs_review
    assert listed(c, "On `feature-stack` but missing here.") == [
        f"- `two` {lost[0][:7]}",
        f"- `one` {lost[1][:7]}",
    ]
    # It replaces the live stack, not the one it was built from.
    assert f"Replaces-stack: {run(stack, 'rev-parse', 'stack')}" in run(
        stack, "show", "-s", "--format=%B", c.head
    )


def test_a_fix_folded_into_a_proposed_stack_is_not_called_missing(stack: Path) -> None:
    """Upstream moved again after the stack was resolved, so the build folds the fix."""
    old = run(stack, "rev-parse", "master")
    fix = add(stack, "one", {"one.c": "a\nb\nC\n"}, "fix one")
    upstream_moves(stack)
    run(stack, "checkout", "-q", "-b", "resolved", "stack")
    run(
        stack,
        "-c",
        "commit.gpgsign=false",
        "rebase",
        "-q",
        "--no-update-refs",
        "--onto",
        "master",
        old,
    )
    upstream_moves(stack, content="newer\n")
    c = built(stack, proposed="resolved")
    assert c.needs_review and c.missing == ()
    assert [f.feature for f in c.folded] == ["one"]
    assert fix != c.folded[0].origin == run(stack, "rev-parse", "resolved")


def test_the_range_diff_shows_a_changed_commit_whatever_its_encoding(stack: Path) -> None:
    text = "".join(f"line {i}\n" for i in range(40))
    add(stack, "two", {"two.c": text}, "longer two")
    run(stack, "checkout", "-q", "-b", "resolved")
    (stack / "two.c").write_bytes(text.encode() + b"caf\xe9\n")
    run(stack, "commit", "-q", "-a", "--amend", "--no-edit", "--no-gpg-sign")
    diff = report(built(stack, proposed="resolved")).partition("<details>")[2]
    assert "longer two" in diff and "++caf?" in diff


def test_a_readme_that_is_not_utf8_reaches_dist_unchanged(stack: Path) -> None:
    run(stack, "checkout", "-q", "master")
    (stack / "README.md").write_bytes(b"# minibwa\n\ncaf\xe9\r\n")
    run(stack, "commit", "-q", "-am", "upstream", "--no-gpg-sign")
    show = ["git", "show", f"{built(stack).head}:README.md"]
    readme = subprocess.run(show, cwd=stack, capture_output=True, check=True).stdout
    assert readme.endswith(b"\ncaf\xe9\r\n")


def test_the_newest_release_measured_reaches_the_readme(stack: Path) -> None:
    text = benchmark_file("a" * 40)
    releases = {f"{BENCH_DIR}/0.7-nh13.{n}.toml": text for n in (9, 10)}
    add(stack, "tooling", releases)
    readme = run(stack, "show", f"{built(stack).head}:README.md")
    assert "release `v0.7-nh13.10`" in readme and "v0.7-nh13.9" not in readme


def test_a_damaged_readme_is_an_expected_failure(stack: Path) -> None:
    upstream_moves(stack, "README.md", "# minibwa\n<!-- DISTRO:BEGIN -->\n")
    with pytest.raises(ReadmeError):
        built(stack)


def test_proposing_the_live_stack_needs_no_review(stack: Path) -> None:
    assert not built(stack, proposed="stack").needs_review


def test_dropping_a_feature_builds_without_it_even_when_nothing_else_moved(stack: Path) -> None:
    c = built(stack, dist=built(stack).head, drop_feature="one")
    assert names(c) == ["tooling", "two"]
    assert not c.needs_review


def test_the_report_names_a_feature_upstream_took_and_a_fix_left_unfolded(stack: Path) -> None:
    add(stack, "three", {"one.c": "a\nTHREE\nc\n"})
    fix = add(stack, "one", {"one.c": "a\nFIXED\nc\n"})
    upstream_moves(stack, "two.c", "x\n")
    c = built(stack)
    assert c.absorbed == ("two",)
    assert listed(c, "Nothing left to apply.") == ["- `two`"]
    assert listed(c, "Fixes left as separate commits") == [f"- `one` {fix[:7]}"]


def test_a_long_range_diff_is_cut_to_fit_an_issue(stack: Path) -> None:
    lines = [f"line {i} {'x' * 60}\n" for i in range(4000)]
    add(stack, "three", {"big.c": "".join(lines)})
    run(stack, "checkout", "-q", "-b", "resolved", "stack^")
    # Every tenth line changes, which is few enough that git still pairs the commits.
    lines[::10] = [f"changed {i} {'y' * 60}\n" for i in range(400)]
    add(stack, "three", {"big.c": "".join(lines)})
    c = built(stack, proposed="resolved")
    text = report(c)
    assert len(c.range_diff) > _MAX_RANGE_DIFF
    assert len(text) < 65_536
    assert "... cut short" in text and text.endswith("</details>")


@pytest.fixture
def remote(stack: Path, tmp_path: Path) -> Path:
    """A bare `fork` remote whose feature-stack is `stack`, with no dist yet."""
    path = tmp_path / "fork.git"
    run(tmp_path, "init", "-q", "--bare", str(path))
    run(stack, "remote", "add", "fork", str(path))
    run(stack, "push", "-q", "fork", "master", "stack:refs/heads/feature-stack")
    return path


def test_publish_moves_both_branches_and_tags(stack: Path, remote: Path) -> None:
    first = built(stack)
    publish(stack, "fork", first.head, "published/1")
    upstream_moves(stack)
    second = built(stack, dist=first.head)
    publish(stack, "fork", second.head, "published/2")
    assert run(remote, "rev-parse", "dist", "feature-stack", "published/1").split() == [
        second.head,
        second.source,
        first.head,
    ]


def test_publishing_twice_is_harmless(stack: Path, remote: Path) -> None:
    c = built(stack)
    publish(stack, "fork", c.head, "published/1")
    publish(stack, "fork", c.head, "published/2")
    assert run(remote, "tag") == "published/1"


@pytest.mark.parametrize("branch", ["feature-stack", "dist"])
def test_publish_refuses_when_a_branch_moved_and_changes_nothing(
    stack: Path, remote: Path, branch: str
) -> None:
    c = built(stack)
    add(stack, "two", {"two.c": "landed meanwhile\n"})
    run(stack, "push", "-q", "fork", f"stack:refs/heads/{branch}")
    before = run(remote, "show-ref")
    with pytest.raises(StaleCandidate, match=f"^{branch} moved"):
        publish(stack, "fork", c.head, "published/1")
    assert run(remote, "show-ref") == before


def test_publish_refuses_a_commit_that_is_not_a_candidate(stack: Path, remote: Path) -> None:
    with pytest.raises(PublishError, match="not a candidate"):
        publish(stack, "fork", "stack", "published/1")


def test_a_push_that_fails_for_another_reason_is_not_called_stale(
    stack: Path, remote: Path
) -> None:
    c = built(stack)
    hook = remote / "hooks" / "pre-receive"
    hook.write_text("#!/bin/sh\necho denied >&2\nexit 1\n")
    hook.chmod(0o755)
    with pytest.raises(PublishError, match="denied") as caught:
        publish(stack, "fork", c.head, "published/1")
    assert not isinstance(caught.value, StaleCandidate)
