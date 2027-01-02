"""Command-line entry points for the distribution workflows.

Kept thin on purpose: every non-trivial decision lives in a tested module.
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import UTC, datetime
from pathlib import Path

from minibwa_dist import candidate as candidates
from minibwa_dist.bench import check_measured
from minibwa_dist.gates import run_gates
from minibwa_dist.gitutil import GitError, stdout
from minibwa_dist.manifest import ManifestError, load_manifest
from minibwa_dist.reconcile import nomination_candidates, reconcile
from minibwa_dist.render import ReadmeError, render_release_notes
from minibwa_dist.stack import StackConflict, StackError, check_pr, check_stack, live_stack
from minibwa_dist.version import HEADER, VersionError, replace_version, upstream_version

# Exit codes a workflow branches on. 1 is any other failure and 2 is argparse's.
EXIT_CONFLICT = 3
EXIT_STALE = 4


def _candidate(args: argparse.Namespace) -> int:
    repo = Path(args.repo)
    try:
        built = candidates.build(
            repo, args.upstream, args.current, args.dist, args.proposed, args.drop
        )
    except StackConflict as exc:
        print(f"CONFLICT: {exc}", file=sys.stderr)
        conflict = {"feature": exc.feature, "commit": exc.commit, "files": list(exc.files)}
        print(json.dumps({"status": "conflict", **conflict}))
        return EXIT_CONFLICT
    if built is None:
        print(json.dumps({"status": "unchanged"}))
        return 0
    if args.report:
        Path(args.report).write_text(candidates.report(built) + "\n")
    print(
        json.dumps(
            {
                "status": "review" if built.needs_review else "ready",
                "head": built.head,
                "base": built.base,
                "source": built.source,
                "version": built.version,
            }
        )
    )
    return 0


def _publish(args: argparse.Namespace) -> int:
    repo = Path(args.repo)
    sha = stdout(repo, "rev-parse", "--short=7", f"{args.candidate}^{{commit}}")
    tag = f"published/{datetime.now(UTC):%Y-%m-%d}-{sha}"
    try:
        candidates.publish(repo, args.remote, args.candidate, tag)
    except candidates.StaleCandidate as exc:
        print(f"STALE: {exc}", file=sys.stderr)
        return EXIT_STALE
    print(f"published {sha} as {tag}")
    return 0


def _check(args: argparse.Namespace) -> int:
    repo = Path(args.repo)
    if args.head is None:
        manifest = check_stack(repo, live_stack(repo, args.upstream, args.current))
        print(f"{args.current} is a well-formed stack of {len(manifest.features)} features")
        return 0
    commit = check_pr(repo, args.upstream, args.current, args.head)
    print(f"{commit.sha[:7]} applies to {args.current} as part of '{commit.feature}'")
    return 0


def _gates(args: argparse.Namespace) -> int:
    """Run the output gates and turn their verdicts into an exit code."""
    repo = Path(args.repo)
    results = run_gates(
        repo / "minibwa",
        Path(args.stock),
        repo / "test",
        load_manifest(repo),
        Path(args.workdir),
        repo.resolve(),
    )
    for result in results:
        print(f"{'PASS' if result.passed else 'FAIL'}  {result.name}: {result.detail}")
    return 0 if all(result.passed for result in results) else 1


def _stamp(args: argparse.Namespace) -> int:
    """Set MB_VERSION to an exact version, for the release workflow."""
    header = Path(args.repo) / HEADER
    header.write_text(replace_version(header.read_text(), args.version))
    return 0


def _check_bench(args: argparse.Namespace) -> int:
    """Check that the release about to be tagged has its own benchmark numbers."""
    found = check_measured(Path(args.repo), "HEAD", args.version)
    print(f"{args.version} was measured on {found.measured.isoformat()}")
    return 0


def _reconcile(args: argparse.Namespace) -> int:
    manifest = load_manifest(Path(args.repo))
    states = json.loads(Path(args.pr_states).read_text())
    changes = reconcile(manifest, {int(k): v for k, v in states.items()})
    print(
        json.dumps(
            {
                "changes": [{"feature": c.feature, "old": c.old, "new": c.new} for c in changes],
                "nominations": nomination_candidates(manifest),
            }
        )
    )
    return 0


def _upstream_prs(args: argparse.Namespace) -> int:
    """Print each upstream PR number the features record, one per line."""
    for feature in load_manifest(Path(args.repo)).features:
        if feature.upstream.pr is not None:
            print(feature.upstream.pr)
    return 0


def _notes(args: argparse.Namespace) -> int:
    repo = Path(args.repo)
    order = json.loads((repo / candidates.RECORD).read_text())["features"]
    print(
        render_release_notes(
            load_manifest(repo, order),
            Path(args.upstream_notes).read_text(),
            args.upstream_tag,
            upstream_ref=args.upstream_ref,
            benchmark=check_measured(repo, "HEAD", args.version),
        )
    )
    return 0


def _upstream_version(args: argparse.Namespace) -> int:
    print(upstream_version(Path(args.repo), args.rev, args.nearest_tag))
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="minibwa_dist")
    parser.add_argument("--repo", default=".", help="path to the checkout to work in")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser(
        "candidate",
        help=f"build a candidate; exits {EXIT_CONFLICT} if a feature no longer applies",
    )
    p.add_argument("--upstream", required=True, help="upstream commit to build on")
    p.add_argument("--current", required=True, help="the live feature-stack")
    p.add_argument("--dist", default=None, help="the published build; omit before the first one")
    p.add_argument(
        "--proposed", default=None, help="a stack resolved by hand, to use instead of --current"
    )
    p.add_argument("--drop", default=None, metavar="FEATURE", help="leave this feature out")
    p.add_argument("--report", default=None, help="write a markdown description to this file")
    p.set_defaults(func=_candidate)

    p = sub.add_parser(
        "publish",
        help=f"move feature-stack and dist to a candidate; exits {EXIT_STALE} if either moved",
    )
    p.add_argument("--remote", required=True, help="the fork: nh13 locally, origin in CI")
    p.add_argument("--candidate", required=True, help="commit built by `candidate`")
    p.set_defaults(func=_publish)

    p = sub.add_parser("check", help="check a PR, or without --head the stack itself")
    p.add_argument("--upstream", required=True, help="upstream master")
    p.add_argument("--current", required=True, help="the live feature-stack")
    p.add_argument("--head", default=None, help="head commit of the PR")
    p.set_defaults(func=_check)

    p = sub.add_parser("gates", help="run the output gates on a built checkout")
    p.add_argument("--stock", required=True, help="a binary built from unmodified upstream")
    p.add_argument("--workdir", required=True, help="scratch directory for indexes and SAMs")
    p.set_defaults(func=_gates)

    p = sub.add_parser("reconcile", help="compare recorded statuses to live PR states")
    p.add_argument("--pr-states", required=True, help="JSON file: {pr: state}")
    p.set_defaults(func=_reconcile)

    p = sub.add_parser("upstream-prs", help="list the upstream PRs that features record")
    p.set_defaults(func=_upstream_prs)

    p = sub.add_parser("check-bench", help="check that a release has benchmark numbers")
    p.add_argument("--version", required=True, help="version to release, without a leading 'v'")
    p.set_defaults(func=_check_bench)

    p = sub.add_parser("notes", help="render release notes for a published build")
    p.add_argument("--version", required=True, help="version to release, without a leading 'v'")
    p.add_argument("--upstream-notes", required=True, help="file holding upstream's own notes")
    p.add_argument(
        "--upstream-tag",
        required=True,
        help="upstream tag being mirrored, e.g. v0.6; with --upstream-ref, the last tag before it",
    )
    p.add_argument(
        "--upstream-ref", default=None, help="full sha of the untagged upstream commit built on"
    )
    p.set_defaults(func=_notes)

    p = sub.add_parser(
        "upstream-version", help="print upstream's MB_VERSION at a commit, e.g. 0.7-r427"
    )
    p.add_argument("--rev", required=True, help="the untagged upstream commit")
    p.add_argument(
        "--nearest-tag",
        required=True,
        help="the most recent upstream tag before --rev; its maj.min must match",
    )
    p.set_defaults(func=_upstream_version)

    p = sub.add_parser("stamp", help="set MB_VERSION to an exact version string")
    p.add_argument("--version", required=True, help="version to write, without a leading 'v'")
    p.set_defaults(func=_stamp)

    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except (
        ManifestError,
        GitError,
        StackError,
        VersionError,
        ReadmeError,
        candidates.PublishError,
    ) as exc:
        # Expected failures of an unattended run: report the cause, not a traceback.
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
