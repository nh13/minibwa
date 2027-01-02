"""The feature stack: upstream master plus one commit per feature.

Each commit names its feature in a `Feature: <name>` trailer. The first commit for a
feature is the feature; later ones with the same trailer are fixes to it, which `fold`
moves back into it. This tooling is itself a feature, the first on the stack.

The operations take commits and return new ones, built with `git merge-tree` and
`git commit-tree`. None of them touches the worktree, the index or a branch,
so a failure leaves nothing to clean up and the caller decides what to publish.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, replace
from pathlib import Path

from minibwa_dist.bench import load_benchmarks
from minibwa_dist.gitutil import GitError, blob, git, resolve, stdout
from minibwa_dist.manifest import (
    FEATURES_DIR,
    WITHDRAWN_FILE,
    Manifest,
    build_manifest,
    parse_feature,
    parse_withdrawn,
)

TRAILER = "Feature"
_NAME = re.compile(r"[a-z0-9][a-z0-9-]*")


class StackError(RuntimeError):
    """The stack is malformed, or an operation on it cannot be carried out."""


class StackConflict(StackError):
    """A commit would not apply. Names the feature and files for whoever resolves it."""

    def __init__(self, feature: str, commit: str, files: tuple[str, ...]) -> None:
        self.feature = feature
        self.commit = commit
        self.files = files
        super().__init__(f"'{feature}' ({commit[:7]}) conflicts in: {', '.join(files)}")


@dataclass(frozen=True)
class StackCommit:
    """One commit of the stack and the feature it belongs to.

    `origin` is the commit it was read as. Rebuilding changes `sha` to one that may never
    be on any branch, so messages for people name `origin`.
    """

    sha: str
    feature: str
    origin: str


@dataclass(frozen=True)
class FoldResult:
    """The stack after a fold, the fixes it squashed, and those that had to stay put."""

    commits: tuple[StackCommit, ...]
    folded: tuple[StackCommit, ...]
    unfolded: tuple[StackCommit, ...]


def read_stack(repo: Path, base: str, tip: str) -> tuple[StackCommit, ...]:
    """The stack's commits, oldest first.

    Raises `StackError` if `base` is not an ancestor of `tip`, or if any commit is a
    merge or does not carry exactly one `Feature:` trailer.
    """
    merge_base = git(repo, "merge-base", base, tip, check=False).stdout.strip()
    if merge_base != resolve(repo, base):
        raise StackError(f"{base} is not an ancestor of {tip}")
    commits: list[StackCommit] = []
    for line in stdout(repo, "rev-list", "--reverse", "--parents", f"{base}..{tip}").splitlines():
        sha, *parents = line.split()
        if len(parents) != 1:
            raise StackError(f"{sha[:7]} is a merge; the stack must be linear")
        trailers = stdout(
            repo, "show", "-s", f"--format=%(trailers:key={TRAILER},valueonly)", sha
        ).split("\n")
        names = [name.strip() for name in trailers if name.strip()]
        if len(names) != 1:
            raise StackError(f"{sha[:7]} has {len(names)} '{TRAILER}:' trailers, expected 1")
        # The name becomes a file name, so keep it to characters that are safe there.
        if not _NAME.fullmatch(names[0]):
            raise StackError(f"{sha[:7]} has an invalid feature name '{names[0]}'")
        commits.append(StackCommit(sha=sha, feature=names[0], origin=sha))
    return tuple(commits)


def check_stack(repo: Path, commits: Sequence[StackCommit]) -> Manifest:
    """The manifest of a well-formed stack, in stack order. Raises `StackError`.

    Each feature needs a settings file that only its own commits touch. Dropping the
    commits then drops the settings, and neither can exist without the other.

    The benchmark files are parsed too, because a bad one would stop every later sync.
    """
    if not commits:
        raise StackError("the stack is empty")
    for commit in commits:
        for path in _changed(repo, commit.sha):
            if path.startswith(f"{FEATURES_DIR}/") and path != _settings(commit.feature):
                raise StackError(
                    f"{commit.origin[:7]} belongs to '{commit.feature}' but changes {path}"
                )
    tip = commits[-1].sha
    listed = stdout(repo, "ls-tree", "-r", "--name-only", tip, "--", f"{FEATURES_DIR}/")
    # A dict keeps first-appearance order and drops the fixes that follow.
    names = list(dict.fromkeys(c.feature for c in commits))
    if odd := set(listed.splitlines()) ^ {_settings(n) for n in names}:
        raise StackError(f"features and settings files do not match: {', '.join(sorted(odd))}")
    load_benchmarks(repo, tip)
    return build_manifest(
        (parse_feature(n, blob(repo, tip, _settings(n))) for n in names),
        parse_withdrawn(blob(repo, tip, WITHDRAWN_FILE)),
    )


def absorbed(repo: Path, commits: Iterable[StackCommit]) -> tuple[str, ...]:
    """Features whose commits no longer change anything but their settings file.

    Upstream probably took the change, so a person should retire the feature.
    """
    changes: dict[str, set[str]] = {}
    for commit in commits:
        changes.setdefault(commit.feature, set()).update(_changed(repo, commit.sha))
    return tuple(name for name, paths in changes.items() if paths <= {_settings(name)})


def missing_commits(
    repo: Path, current: Iterable[StackCommit], proposed: Iterable[StackCommit]
) -> tuple[StackCommit, ...]:
    """Commits of `current` with no counterpart in `proposed`.

    A rebase keeps the author, author date and subject, so those identify a commit. A
    stack resolved by hand lacks one when the resolution lost it, or when a PR landed
    after the work began.
    """

    def key(commit: StackCommit) -> tuple[str, str]:
        return commit.feature, stdout(repo, "show", "-s", "--format=%ae %at %s", commit.sha)

    kept = {key(c) for c in proposed}
    return tuple(c for c in current if key(c) not in kept)


def _settings(feature: str) -> str:
    return f"{FEATURES_DIR}/{feature}.toml"


def _changed(repo: Path, sha: str) -> list[str]:
    return stdout(
        repo, "diff-tree", "-r", "--no-renames", "--no-commit-id", "--name-only", sha
    ).splitlines()


def _apply(repo: Path, onto: str, commit: StackCommit) -> str:
    """The tree from applying `commit`'s change on `onto`, as a cherry-pick would."""
    args = (
        "merge-tree",
        "--write-tree",
        "--name-only",
        "--no-messages",
        f"--merge-base={commit.sha}^",
        onto,
        commit.sha,
    )
    result = git(repo, *args, check=False)
    # 0 is clean and 1 is a conflict. Anything else is git failing, which is no
    # verdict on the feature.
    if result.returncode not in (0, 1):
        raise GitError(result.returncode, result.args, result.stdout, result.stderr)
    tree, *files = result.stdout.splitlines()
    if result.returncode == 1:
        raise StackConflict(commit.feature, commit.origin, tuple(f for f in files if f))
    return tree


def _recommit(repo: Path, original: str, tree: str, parent: str, message: str | None = None) -> str:
    """`original` with a new tree and parent, keeping its author, date and message.

    Returns `original` itself when nothing would change, so an untouched commit keeps
    its sha and signature.
    """
    if (
        message is None
        and stdout(repo, "rev-parse", f"{original}^") == parent
        and stdout(repo, "rev-parse", f"{original}^{{tree}}") == tree
    ):
        return original
    name, email, date = stdout(
        repo, "show", "-s", "--date=raw", "--format=%an%x00%ae%x00%ad", original
    ).split("\0")
    if message is None:
        message = stdout(repo, "show", "-s", "--format=%B", original)
    author = {
        "GIT_AUTHOR_NAME": name,
        "GIT_AUTHOR_EMAIL": email,
        "GIT_AUTHOR_DATE": f"@{date}",
    }
    return git(
        repo, "commit-tree", tree, "-p", parent, env=author, stdin=message.rstrip() + "\n"
    ).stdout.strip()


def _replay(repo: Path, onto: str, commits: Sequence[StackCommit]) -> list[StackCommit]:
    """`commits` applied in order on `onto`. Raises `StackConflict` at the first failure."""
    replayed: list[StackCommit] = []
    for commit in commits:
        onto = _recommit(repo, commit.sha, _apply(repo, onto, commit), onto)
        replayed.append(replace(commit, sha=onto))
    return replayed


def rebase(repo: Path, commits: Sequence[StackCommit], onto: str) -> tuple[StackCommit, ...]:
    """The stack moved onto `onto`. Raises `StackConflict` if a commit does not apply."""
    return tuple(_replay(repo, resolve(repo, onto), commits))


def drop(repo: Path, commits: Sequence[StackCommit], feature: str) -> tuple[StackCommit, ...]:
    """The stack without `feature` and its fixes. Raises `StackError` if others need it.

    That is not a `StackConflict`, which means upstream changed under a feature.
    """
    kept = [c for c in commits if c.feature != feature]
    if len(kept) == len(commits):
        raise StackError(f"no commit on the stack belongs to '{feature}'")
    try:
        return tuple(_replay(repo, resolve(repo, f"{commits[0].sha}^"), kept))
    except StackConflict as exc:
        raise StackError(
            f"cannot drop '{feature}': '{exc.feature}' ({exc.commit[:7]}) needs it "
            f"in {', '.join(exc.files)}"
        ) from exc


def fold(repo: Path, commits: Sequence[StackCommit]) -> FoldResult:
    """Squash each fix into its feature's commit, leaving the final tree unchanged.

    A fix that conflicts with a feature it would move past stays where it is, as does
    one whose move would change the tree. The feature keeps its own message; the fix's
    message stays readable in the PR it came from.
    """
    commits = list(commits)
    folded: list[StackCommit] = []
    unfolded: list[StackCommit] = []
    index = 0
    while index < len(commits):
        fix = commits[index]
        home = next(i for i, c in enumerate(commits) if c.feature == fix.feature)
        if home == index:
            index += 1
            continue
        moved = _fold_one(repo, commits, home, index)
        if moved is None:
            unfolded.append(fix)
            index += 1
            continue
        # The fix is gone, so `index` now names the commit that followed it.
        commits = moved
        folded.append(fix)
    return FoldResult(commits=tuple(commits), folded=tuple(folded), unfolded=tuple(unfolded))


def _fold_one(
    repo: Path, commits: list[StackCommit], home: int, index: int
) -> list[StackCommit] | None:
    """`commits` with the one at `index` squashed into the one at `home`, or None."""
    feature, fix = commits[home], commits[index]
    parent = stdout(repo, "rev-parse", f"{feature.sha}^")
    try:
        squashed = _recommit(repo, feature.sha, _apply(repo, feature.sha, fix), parent)
        between = _replay(repo, squashed, commits[home + 1 : index])
    except StackConflict:
        return None
    last = between[-1].sha if between else squashed
    if stdout(repo, "rev-parse", f"{last}^{{tree}}") != stdout(
        repo, "rev-parse", f"{fix.sha}^{{tree}}"
    ):
        return None
    # The tree matches what came before, so the rest re-applies without conflict.
    after = _replay(repo, last, commits[index + 1 :])
    return [*commits[:home], replace(feature, sha=squashed), *between, *after]


def live_stack(repo: Path, upstream: str, current: str) -> tuple[StackCommit, ...]:
    """The commits of the stack `current`, which may be behind `upstream`."""
    return read_stack(repo, stdout(repo, "merge-base", upstream, current), current)


def check_pr(repo: Path, upstream: str, current: str, head: str) -> StackCommit:
    """The one commit of a PR against the stack `current`, checked. Raises `StackError`.

    It must carry a valid trailer, apply to the stack as it is now, and leave the stack
    well-formed.
    """
    tip = resolve(repo, current)
    fork_point = git(repo, "merge-base", tip, head, check=False).stdout.strip()
    if not fork_point:
        raise StackError(f"{head[:7]} shares no history with {current}")
    commits = read_stack(repo, fork_point, head)
    if len(commits) != 1:
        raise StackError(
            f"the PR has {len(commits)} commits that are not on the stack, expected 1. Squash "
            "your own into one. If the others are old copies of the stack's, it was rebased "
            'after you branched: see "Updating a PR" in minibwa_dist/README.md'
        )
    check_stack(repo, [*live_stack(repo, upstream, tip), *_replay(repo, tip, commits)])
    return commits[0]
