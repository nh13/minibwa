"""Generate the distribution's documentation from the manifest.

The manifest is the source of truth; every human-readable list of what this
fork contains is derived from it, so the two cannot drift.
"""

from __future__ import annotations

from minibwa_dist.manifest import Manifest

UPSTREAM = "lh3/minibwa"
BLOCK_BEGIN = "<!-- DISTRO:BEGIN -->"
BLOCK_END = "<!-- DISTRO:END -->"

# The benchmark CTA is generated OUT OF TREE by the bench harness
# (minibwa-ab-bench: `python -m cta.bench render`) and committed here as a
# self-contained artifact. This file consumes it; it never measures anything.
# Keep `render_cta` in sync with that harness's cta/render_cta.py -- the artifact
# format below is the contract between them. See CLAUDE.md "The CTA design".
CTA_ARTEFACT = "minibwa_dist/cta.md"
CTA_FEATURES_MARKER = "<!-- CTA:FEATURES "
CTA_DATE_MARKER = "<!-- CTA:MEASURED "
CTA_MARKER_END = " -->"

BANNER = """\
> **This is a downstream build of [lh3/minibwa](https://github.com/lh3/minibwa).**
> It carries changes upstream declined, plus a few not yet offered. Upstream remains the source
> of truth for everything else.
>
> **Install from a release tag, not from a branch.** Tags such as `v0.6-nh13.1` are immutable;
> the `dist` branch is rebuilt and force-pushed whenever upstream or a feature changes, and will
> rewind under you. `minibwa version` reports the downstream version, and it appears in the
> `@PG VN:` tag of every SAM file this build writes, so output is always traceable to the build
> that produced it.
>
> Bug reports for anything in the table below belong here, not upstream.
> Changes investigated and deliberately not shipped are in [`GRAVEYARD.md`](GRAVEYARD.md).
"""


class ReadmeError(ValueError):
    """The README's generated block is damaged."""


def _pr_ref(pr: int | None) -> str:
    return f"[{UPSTREAM}#{pr}](https://github.com/{UPSTREAM}/pull/{pr})" if pr else "—"


def render_cta(cta: str | None, manifest: Manifest) -> str:
    """The benchmark headline for the README front page, or "" / a pending line.

    The artifact records the feature set the numbers were measured against. If
    that set matches the manifest being built, the numbers are shown; if it
    drifted (a feature added or removed since), they are hidden behind a
    one-line "pending re-measurement" note -- the hard-hide rule, so the front
    page never advertises numbers for a build it no longer describes. A missing
    artifact (never measured) renders nothing.

    A names-level check: a same-name feature re-cut is not caught here; the
    measured date in the artifact's caption carries that staleness instead.

    The result depends only on the artifact and the feature names, so rendering
    twice gives the same bytes.
    """
    if cta is None:
        return ""
    measured: set[str] = set()
    date = "an earlier run"
    body: list[str] = []
    for line in cta.splitlines():
        if line.startswith(CTA_FEATURES_MARKER) and line.endswith(CTA_MARKER_END):
            names = line[len(CTA_FEATURES_MARKER) : -len(CTA_MARKER_END)]
            measured = {n.strip() for n in names.split(",") if n.strip()}
        elif line.startswith(CTA_DATE_MARKER) and line.endswith(CTA_MARKER_END):
            date = line[len(CTA_DATE_MARKER) : -len(CTA_MARKER_END)].strip()
        else:
            body.append(line)
    if measured and measured == {f.name for f in manifest.features}:
        return "\n".join(body).strip()
    return (
        "> ⚡ **Benchmark numbers are hidden pending re-measurement** — the "
        f"distribution's feature set has changed since they were last measured ({date})."
    )


def render_feature_table(manifest: Manifest) -> str:
    """A markdown table of everything the distribution adds to upstream."""
    lines = [
        "| feature | upstream | status | output | summary |",
        "|---|---|---|---|---|",
    ]
    for feature in manifest.features:
        lines.append(
            f"| `{feature.name}` | {_pr_ref(feature.upstream.pr)} "
            f"| {feature.upstream.status} | {feature.output} | {feature.summary} |"
        )
    return "\n".join(lines)


def render_graveyard(manifest: Manifest) -> str:
    """Investigated and deliberately not shipped, each with its disproof."""
    parts = [
        "# Graveyard",
        "",
        "Changes investigated and deliberately **not** shipped. They are recorded so the",
        "same idea is not re-litigated, and their branches are kept so each disproof stays",
        "reproducible: the branch is the artifact you can check out and re-measure.",
        "Nothing here is a candidate for upstreaming.",
        "",
        "The report path on each entry names the maintainer's own analysis notes. Those",
        "are not part of this repository — the branch and this summary are what travel",
        "with the distribution.",
        "",
    ]
    for item in manifest.withdrawn:
        parts += [
            f"## `{item.name}`",
            "",
            f"- **Branch:** `{item.branch}`",
            f"- **Report:** `{item.report}`",
            "",
            item.summary,
            "",
        ]
    return "\n".join(parts)


def render_release_notes(
    manifest: Manifest,
    upstream_notes: str,
    upstream_tag: str,
    *,
    upstream_ref: str | None = None,
) -> str:
    """Release notes: upstream's own, plus what this distribution adds.

    With `upstream_ref`, the build is of an untagged upstream commit and
    `upstream_tag` is the nearest tag before it. There is no upstream release to
    quote then, so `upstream_notes` is expected to be the commit log since that
    tag, and the headings say so.
    """
    tag_link = f"[{upstream_tag}](https://github.com/{UPSTREAM}/releases/tag/{upstream_tag})"
    if upstream_ref is None:
        header = (
            f"Downstream build of [{UPSTREAM} {upstream_tag}]"
            f"(https://github.com/{UPSTREAM}/releases/tag/{upstream_tag})."
        )
        heading = "## Upstream release notes"
    else:
        header = (
            f"Downstream build of [{UPSTREAM}@{upstream_ref[:7]}]"
            f"(https://github.com/{UPSTREAM}/commit/{upstream_ref}), "
            f"an untagged upstream commit after {tag_link}."
        )
        heading = f"## Upstream changes since {upstream_tag}"
    parts = [
        header,
        "",
        heading,
        "",
        upstream_notes,
        "",
        "## Added by this distribution",
        "",
        render_feature_table(manifest),
        "",
    ]
    return "\n".join(parts)


def update_readme(text: str, manifest: Manifest, cta: str | None = None) -> str:
    """The README `text` with the distribution's banner and feature table refreshed.

    The block is delimited, so rendering again replaces it and leaves upstream's own
    prose alone. `cta` is the benchmark artifact to put above the banner, if any (see
    `render_cta`).

    Raises `ReadmeError` unless there are no markers or exactly one well-ordered pair.
    Rewriting around a damaged block could delete upstream's text.
    """
    headline = render_cta(cta, manifest)
    lead = f"{headline}\n\n" if headline else ""
    block = f"{BLOCK_BEGIN}\n{lead}{BANNER}\n{render_feature_table(manifest)}\n{BLOCK_END}"

    counts = (text.count(BLOCK_BEGIN), text.count(BLOCK_END))
    if counts == (1, 1) and text.index(BLOCK_BEGIN) < text.index(BLOCK_END):
        head, _, rest = text.partition(BLOCK_BEGIN)
        return f"{head}{block}{rest.partition(BLOCK_END)[2]}"
    if counts != (0, 0):
        raise ReadmeError(
            f"README.md: expected one {BLOCK_BEGIN} ... {BLOCK_END} pair in that order, "
            f"found {counts[0]} begin and {counts[1]} end marker(s); repair it by hand"
        )

    # First insertion: after the title line if there is one, else at the top.
    lines = text.splitlines(keepends=True)
    at = 1 if lines and lines[0].startswith("#") else 0
    return "".join(lines[:at]) + f"\n{block}\n\n" + "".join(lines[at:])
