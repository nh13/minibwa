"""Build and publish a candidate: the feature stack on current upstream, plus generated files.

The generated files (README block, GRAVEYARD.md, version, dist-manifest.json) go in one
last commit that never lands on the stack, so the stack holds only hand-written work.

That commit's trailers record what `feature-stack` and `dist` pointed at when it was
built. Publishing replaces exactly those commits or fails, so anything that landed in
between is never overwritten.
"""

from __future__ import annotations

import json
import re
import tempfile
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

from minibwa_dist.gitutil import blob, git, git_ok, resolve, stdout
from minibwa_dist.manifest import Manifest
from minibwa_dist.render import CTA_ARTEFACT, UPSTREAM, render_graveyard, update_readme
from minibwa_dist.stack import (
    StackCommit,
    StackError,
    absorbed,
    check_stack,
    drop,
    fold,
    missing_commits,
    read_stack,
    rebase,
)
from minibwa_dist.version import HEADER, dev_version, replace_version

STACK_BRANCH = "feature-stack"
DIST_BRANCH = "dist"
RECORD = "dist-manifest.json"

_REPLACES_STACK = "Replaces-stack"
_REPLACES_DIST = "Replaces-dist"
# What `--force-with-lease` reads as "this ref must not exist yet".
_ABSENT = "0" * 40
_SHA = re.compile(r"[0-9a-f]{40}")

# GitHub refuses an issue body over 65,536 characters.
_MAX_RANGE_DIFF = 50_000


class PublishError(RuntimeError):
    """The candidate could not be published."""


class StaleCandidate(PublishError):
    """`feature-stack` or `dist` moved after the candidate was built. Build a new one."""


@dataclass(frozen=True)
class Candidate:
    """A build ready to be gated and published.

    `needs_review` is true when the stack did not come from `feature-stack` by an
    automatic rebase, i.e. someone resolved it by hand.
    """

    head: str
    base: str
    source: str
    version: str
    manifest: Manifest
    needs_review: bool
    missing: tuple[StackCommit, ...]
    absorbed: tuple[str, ...]
    folded: tuple[StackCommit, ...]
    unfolded: tuple[StackCommit, ...]
    range_diff: str


def build(
    repo: Path,
    upstream: str,
    current: str,
    dist: str | None,
    proposed: str | None = None,
    drop_feature: str | None = None,
) -> Candidate | None:
    """Build the candidate for the stack `current` on `upstream`.

    `dist` is the published build, or None before the first one. `proposed` is a stack
    resolved by hand to use instead of `current`, and `drop_feature` leaves a feature out.
    Returns None when `dist` already is this build. Raises `StackConflict` when a feature
    no longer applies.
    """
    base = resolve(repo, upstream)
    current_tip = resolve(repo, current)
    current_base = _merge_base(repo, base, current_tip)
    tip = resolve(repo, proposed) if proposed else current_tip
    old_base = _merge_base(repo, base, tip)
    record = _record(repo, dist)
    if (
        not drop_feature
        and tip == current_tip
        and (record.get("base"), record.get("source")) == (base, tip)
    ):
        return None

    needs_review = tip != current_tip
    given = read_stack(repo, old_base, tip)
    commits = drop(repo, given, drop_feature) if drop_feature else given
    folded: tuple[StackCommit, ...] = ()
    unfolded: tuple[StackCommit, ...] = ()
    if old_base != base:
        result = fold(repo, commits)
        folded, unfolded = result.folded, result.unfolded
        commits = rebase(repo, result.commits, base)

    manifest = check_stack(repo, commits)
    tip = commits[-1].sha
    version = dev_version(blob(repo, tip, HEADER), tip)
    head = _generate(
        repo, tip, manifest, base, version, current_tip, resolve(repo, dist) if dist else _ABSENT
    )
    missing: tuple[StackCommit, ...] = ()
    if needs_review:
        # Compared before folding, which would make a folded fix look lost.
        missing = missing_commits(repo, read_stack(repo, current_base, current_tip), given)
    return Candidate(
        head=head,
        base=base,
        source=tip,
        version=version,
        manifest=manifest,
        needs_review=needs_review,
        missing=missing,
        absorbed=absorbed(repo, commits),
        folded=folded,
        unfolded=unfolded,
        range_diff=_range_diff(repo, current_base, current_tip, base, tip),
    )


def _merge_base(repo: Path, a: str, b: str) -> str:
    result = git(repo, "merge-base", a, b, check=False)
    if result.returncode != 0:
        raise StackError(f"{a[:7]} and {b[:7]} share no history")
    return result.stdout.strip()


def _record(repo: Path, dist: str | None) -> Mapping[str, object]:
    """The `dist-manifest.json` of the published build, or {} if there is none to read."""
    if dist is None:
        return {}
    show = git(repo, "show", f"{dist}:{RECORD}", check=False)
    try:
        record = json.loads(show.stdout) if show.returncode == 0 else {}
    except ValueError:
        return {}
    return record if isinstance(record, dict) else {}


def _generate(
    repo: Path,
    tip: str,
    manifest: Manifest,
    base: str,
    version: str,
    replaces_stack: str,
    replaces_dist: str,
) -> str:
    """`tip` plus one commit holding every generated file."""
    record = {
        "base": base,
        "source": tip,
        "version": version,
        "features": [f.name for f in manifest.features],
    }
    has_cta = git_ok(repo, "cat-file", "-e", f"{tip}:{CTA_ARTEFACT}")
    files = {
        "README.md": update_readme(
            blob(repo, tip, "README.md"),
            manifest,
            blob(repo, tip, CTA_ARTEFACT) if has_cta else None,
        ),
        "GRAVEYARD.md": render_graveyard(manifest) + "\n",
        HEADER: replace_version(blob(repo, tip, HEADER), version),
        RECORD: json.dumps(record, indent=2) + "\n",
    }
    message = (
        f"build: {version}\n\n"
        "Generated files only; everything else is in the commits below.\n\n"
        f"{_REPLACES_STACK}: {replaces_stack}\n{_REPLACES_DIST}: {replaces_dist}\n"
    )
    with tempfile.TemporaryDirectory() as tmp:
        index = {"GIT_INDEX_FILE": str(Path(tmp) / "index")}
        git(repo, "read-tree", tip, env=index)
        for path, text in files.items():
            sha = git(repo, "hash-object", "-w", "--stdin", stdin=text).stdout.strip()
            git(repo, "update-index", "--add", "--cacheinfo", f"100644,{sha},{path}", env=index)
        tree = git(repo, "write-tree", env=index).stdout.strip()
    return git(repo, "commit-tree", tree, "-p", tip, stdin=message).stdout.strip()


def _range_diff(repo: Path, old_base: str, old_tip: str, base: str, tip: str) -> str:
    """The range-diff as text that is safe to print, whatever the files are encoded in."""
    diff = stdout(repo, "range-diff", "--no-color", f"{old_base}..{old_tip}", f"{base}..{tip}")
    return diff.encode(errors="replace").decode()


def _bullets(commits: tuple[StackCommit, ...]) -> list[str]:
    return [f"- `{c.feature}` {c.origin[:7]}" for c in commits]


def report(candidate: Candidate) -> str:
    """Markdown describing the candidate, for the run summary or the review issue."""
    names = ", ".join(f"`{f.name}`" for f in candidate.manifest.features)
    parts = [
        f"**{candidate.version}**, candidate `{candidate.head[:7]}`, on upstream "
        f"[`{candidate.base[:7]}`](https://github.com/{UPSTREAM}/commit/{candidate.base}).",
        "",
        f"**{len(candidate.manifest.features)} features:** {names}",
        "",
    ]
    if candidate.missing:
        parts += [
            f"**On `{STACK_BRANCH}` but missing here.** Publishing removes these commits:",
            "",
            *_bullets(candidate.missing),
            "",
        ]
    if candidate.absorbed:
        parts += [
            "**Nothing left to apply.** Upstream probably took these features; drop them:",
            "",
            *[f"- `{name}`" for name in candidate.absorbed],
            "",
        ]
    if candidate.folded:
        parts += [
            "**Fixes folded into their feature.** The diff below shows them as removed:",
            "",
            *_bullets(candidate.folded),
            "",
        ]
    if candidate.unfolded:
        parts += [
            "**Fixes left as separate commits**, because folding them in would conflict:",
            "",
            *_bullets(candidate.unfolded),
            "",
        ]
    diff = candidate.range_diff
    if len(diff) > _MAX_RANGE_DIFF:
        diff = diff[:_MAX_RANGE_DIFF] + "\n... cut short; run `git range-diff` for the rest"
    # Tildes, because the diff itself can contain backtick fences.
    parts += [
        "<details><summary>How each commit changed</summary>",
        "",
        "~~~~~~~~diff",
        diff,
        "~~~~~~~~",
        "",
        "</details>",
    ]
    return "\n".join(parts)


def publish(repo: Path, remote: str, candidate: str, tag: str) -> None:
    """Move `feature-stack` and `dist` on `remote` to `candidate`, and tag it.

    One atomic push, so either everything moves or nothing does. Raises
    `StaleCandidate` if either branch moved since the candidate was built.
    """
    head = resolve(repo, candidate)
    leases = {
        STACK_BRANCH: _trailer(repo, head, _REPLACES_STACK),
        DIST_BRANCH: _trailer(repo, head, _REPLACES_DIST),
    }
    live = {branch: _remote_sha(repo, remote, branch) for branch in leases}
    if live == {STACK_BRANCH: resolve(repo, f"{head}^"), DIST_BRANCH: head}:
        return  # A rerun after a successful publish.
    push = git(
        repo,
        "push",
        "--atomic",
        *[f"--force-with-lease=refs/heads/{b}:{sha}" for b, sha in leases.items()],
        remote,
        f"{head}^:refs/heads/{STACK_BRANCH}",
        f"{head}:refs/heads/{DIST_BRANCH}",
        f"{head}:refs/tags/{tag}",
        check=False,
    )
    if push.returncode == 0:
        return
    moved = [b for b, sha in leases.items() if _remote_sha(repo, remote, b) != sha]
    if moved:
        raise StaleCandidate(f"{' and '.join(moved)} moved since {head[:7]} was built")
    raise PublishError(f"push failed: {push.stderr.strip()}")


def _trailer(repo: Path, sha: str, key: str) -> str:
    value = stdout(repo, "show", "-s", f"--format=%(trailers:key={key},valueonly)", sha)
    if not _SHA.fullmatch(value):
        raise PublishError(f"{sha[:7]} is not a candidate: it has no '{key}' trailer")
    return value


def _remote_sha(repo: Path, remote: str, branch: str) -> str:
    line = stdout(repo, "ls-remote", remote, f"refs/heads/{branch}")
    return line.split()[0] if line else _ABSENT
