"""Generate the distribution's documentation from the manifest.

The manifest is the source of truth; every human-readable list of what this
fork contains is derived from it, so the two cannot drift. `README.md` gets a short
block, and `FEATURES.md` the full list.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable
from dataclasses import dataclass

from minibwa_dist.bench import Benchmark
from minibwa_dist.manifest import Feature, Manifest, Withdrawn

UPSTREAM = "lh3/minibwa"
FORK = "nh13/minibwa"
FEATURES_FILE = "FEATURES.md"
BLOCK_BEGIN = "<!-- DISTRO:BEGIN -->"
BLOCK_END = "<!-- DISTRO:END -->"

_ACTIONS = f"https://github.com/{FORK}/actions/workflows/distro-sync.yml"
BADGES = f"""\
[![Release](https://img.shields.io/github/v/release/{FORK})](https://github.com/{FORK}/releases)
[![Build and comparison with stock]({_ACTIONS}/badge.svg)]({_ACTIONS})
"""

# Upstream's badges for its own downloads, packages and build. They would describe stock
# minibwa on this front page, so publishing leaves them out. Its preprint badge stays.
_UPSTREAM_BADGES = (
    "[![GitHub Downloads](",
    "[![Bioconda](",
    "[![Homebrew](",
    "[![Build Status](",
)
_UPSTREAM_CLONE = f"git clone https://github.com/{UPSTREAM}"
_FORK_CLONE = f"git clone https://github.com/{FORK}"


class ReadmeError(ValueError):
    """The README's generated block is damaged."""


def _pr_link(repo: str, pr: int) -> str:
    return f"[{repo}#{pr}](https://github.com/{repo}/pull/{pr})"


def _count(n: int, noun: str) -> str:
    return f"{n} {noun}" if n == 1 else f"{n} {noun}s"


def _sentence(text: str) -> str:
    """`text` with exactly one period at the end."""
    return text.rstrip(".") + "."


def _upstream(feature: Feature) -> str:
    """Where the feature stands with upstream."""
    status, pr = feature.upstream.status, feature.upstream.pr
    if status == "unsubmitted":
        return "no PR of its own"
    word = "declined" if status == "rejected" else status
    return f"{_pr_link(UPSTREAM, pr)}, {word}" if pr else word


@dataclass(frozen=True)
class _Group:
    """One section of FEATURES.md. Every feature is in exactly one of `_GROUPS`."""

    title: str
    intro: str
    same_output: bool
    holds: Callable[[Feature], bool]

    def pick(self, manifest: Manifest) -> list[Feature]:
        return [
            f
            for f in manifest.features
            if (f.output == "identical") == self.same_output and self.holds(f)
        ]


_TESTED = (
    "These changes are meant to give exactly stock's output, and a PR whose records differ on "
    "the comparison reads is refused."
)
_SPEEDUPS = (
    "Each speedup quoted here was measured when that change was written, on the data and machine "
    "available then. They do not add up, and none of them describes the whole build."
)
_GROUPS = (
    _Group(
        "Output differs with no new option",
        "These can change records in ordinary use.",
        False,
        lambda f: f.output == "changes-output" or f.trigger == "default",
    ),
    _Group(
        "Output differs only where stock is wrong",
        "Stock prints a wrong number, loses reads, accepts settings that it cannot handle, "
        "or crashes in these cases.",
        False,
        lambda f: f.trigger == "stock-error",
    ),
    _Group(
        "Output differs only with a new option",
        "Without the option, the output is the same as stock's.",
        False,
        lambda f: f.trigger == "new-option",
    ),
    _Group(
        "Output can differ, not sorted yet",
        "The output differs only under the condition given with each feature.",
        False,
        lambda f: f.output == "conditional" and f.trigger is None,
    ),
    _Group(
        "Same output, faster",
        f"{_TESTED} {_SPEEDUPS}",
        True,
        lambda f: f.kind == "speed",
    ),
    _Group(
        "Same output, other changes",
        _TESTED,
        True,
        lambda f: f.kind not in (None, "speed"),
    ),
    _Group(
        "Same output, not sorted yet",
        f"{_TESTED} {_SPEEDUPS}",
        True,
        lambda f: f.kind is None,
    ),
)


def _entry(feature: Feature, level: int) -> list[str]:
    """One feature whose output can differ, as a heading and a list of facts."""
    lines = [
        f"{'#' * level} {feature.title or feature.name}",
        "",
        _sentence(feature.summary),
        "",
    ]
    if feature.condition:
        lines.append(f"- **Differs when:** {feature.condition}")
    if feature.options:
        lines.append(f"- **Options:** {_options(feature.options)}")
    if feature.restore:
        lines.append(f"- **Stock's output:** {feature.restore}")
    if feature.behaviour:
        lines.append(f"- **Also:** {feature.behaviour}")
    return [*lines, f"- **Feature:** `{feature.name}`; upstream: {_upstream(feature)}", ""]


def _table(columns: Iterable[str], rows: Iterable[Iterable[str]]) -> list[str]:
    def line(cells: Iterable[str]) -> str:
        return "| " + " | ".join(c.replace("|", "\\|") for c in cells) + " |"

    columns = list(columns)
    return [line(columns), "|" + "---|" * len(columns), *map(line, rows)]


def _options(options: Iterable[str]) -> str:
    return ", ".join(f"`{o}`" for o in options)


def _detail(feature: Feature) -> str:
    """The description of a feature with stock's output, for a table cell."""
    parts = [f"**{_sentence(feature.title)}**"] if feature.title else []
    parts.append(_sentence(feature.summary))
    if feature.behaviour:
        parts.append(_sentence(feature.behaviour))
    if feature.options:
        parts.append(f"Options: {_options(feature.options)}.")
    if feature.restore:
        parts.append(f"For stock's behaviour: {_sentence(feature.restore)}")
    return " ".join(parts)


def render_features(manifest: Manifest, level: int = 2) -> str:
    """Every feature, grouped by whether and when its output differs from stock.

    `level` is the heading level of the groups.
    """
    parts: list[str] = []
    for group in _GROUPS:
        features = group.pick(manifest)
        if not features:
            continue
        parts += [f"{'#' * level} {group.title}", "", group.intro, ""]
        if group.same_output:
            rows = ((f"`{f.name}`", _detail(f), _upstream(f)) for f in features)
            parts += [*_table(("feature", "what it does", "upstream"), rows), ""]
        else:
            for feature in features:
                parts += _entry(feature, level + 1)
    return "\n".join(parts)


def _withdrawn(item: Withdrawn) -> list[str]:
    lines = [f"### `{item.name}`", "", item.summary, ""]
    if item.report:
        lines.append(f"- **Report:** [`{item.report}`]({item.report})")
    if item.pr:
        lines.append(f"- **PR:** {_pr_link(FORK, item.pr)}")
    if item.branch:
        lines.append(
            f"- **Branch:** [`{item.branch}`](https://github.com/{FORK}/tree/{item.branch})"
        )
    return [*lines, ""]


def render_features_page(manifest: Manifest, base: str) -> str:
    """`FEATURES.md`: everything the distribution adds, and what was tried and left out.

    `base` is the sha of the upstream commit that this build adds to, which is the stock
    version that the page compares with.
    """
    parts = [
        "# How this build differs from stock minibwa",
        "",
        f"This build is [{UPSTREAM}@{base[:7]}](https://github.com/{UPSTREAM}/commit/{base}), "
        f"called stock below, plus {_count(len(manifest.features), 'change')}. This page is "
        "generated from the settings file of each change.",
        "",
        '"Output" means the SAM records and every header line except `@PG` and `@CO`. Before '
        "each build is published, its records are compared with stock's on a small set of 151 bp "
        "read pairs. That set has no long reads, so for those this page relies on the tests and "
        "reviews of each change.",
        "",
        render_features(manifest),
    ]
    if manifest.withdrawn:
        parts += [
            "## Tried and not shipped",
            "",
            "Recorded so that nobody has to try the same idea twice. The branches named here are "
            "kept, so each result can be checked.",
            "",
        ]
        for item in manifest.withdrawn:
            parts += _withdrawn(item)
    return "\n".join(parts).rstrip("\n") + "\n"


def render_benchmark(benchmark: Benchmark) -> str:
    """The numbers of one release, labelled with the release and the day they were measured."""
    return "\n".join(
        [
            f"**Speed of release `v{benchmark.version}`**",
            "",
            *_table(benchmark.columns, benchmark.rows),
            "",
            f"<sub>{benchmark.setup.rstrip('.')}. Measured {benchmark.measured.isoformat()} on "
            f"`{benchmark.commit[:7]}`. Newer builds may differ.</sub>",
        ]
    )


def render_digest(manifest: Manifest) -> str:
    """What the distribution is and what it changes, in a few lines for the README."""
    features = manifest.features
    # The name breaks ties, because sets have no fixed order.
    options = sorted(
        {o for f in features for o in f.options}, key=lambda o: (o.lstrip("-").lower(), o)
    )
    offered = {
        status: sum(f.upstream.status == status for f in features)
        for status in ("unsubmitted", "open", "rejected")
    }
    lines = [
        f"> **This is a downstream build of [{UPSTREAM}](https://github.com/{UPSTREAM})**: "
        f"upstream plus {_count(len(features), 'change')}. Open as upstream PRs: "
        f"{offered['open']}. Declined upstream: {offered['rejected']}. With no upstream PR of "
        f"their own: {offered['unsubmitted']}.",
        ">",
    ]
    counted = [(g, len(g.pick(manifest))) for g in _GROUPS]
    groups = [
        f"> - **{g.title}:** {_count(n, 'change')}."
        for same in (True, False)
        for g, n in counted
        if n and g.same_output == same
    ]
    if options:
        groups.append(f"> - **New options:** {_options(options)}.")
    if groups:
        lines += [*groups, ">"]
    lines += [
        f"> [`{FEATURES_FILE}`]({FEATURES_FILE}) describes every change and when its output "
        "differs from stock's. Report bugs in them "
        f"[here](https://github.com/{FORK}/issues), not upstream.",
        ">",
        "> **For a fixed version, install a "
        f"[release](https://github.com/{FORK}/releases/latest)** with "
        f"`{_FORK_CLONE} --branch <release>`. The default branch, `dist`, is rebuilt and "
        "force-pushed whenever upstream or a change here moves. `minibwa version` and the "
        "`@PG VN:` tag of every SAM file name the build.",
    ]
    return "\n".join(lines)


def render_release_notes(
    manifest: Manifest,
    upstream_notes: str,
    upstream_tag: str,
    *,
    upstream_ref: str | None = None,
    benchmark: Benchmark | None = None,
) -> str:
    """Release notes: upstream's own, plus what this distribution adds.

    With `upstream_ref`, the build is of an untagged upstream commit and
    `upstream_tag` is the nearest tag before it. There is no upstream release to
    quote then, so `upstream_notes` is expected to be the commit log since that
    tag, and the headings say so. `benchmark` holds this release's own numbers.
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
        *([render_benchmark(benchmark), ""] if benchmark else []),
        heading,
        "",
        upstream_notes,
        "",
        "## Added by this distribution",
        "",
        render_features(manifest, level=3),
    ]
    return "\n".join(parts)


def _for_this_fork(text: str) -> str:
    """Upstream's part of the README, without its badges and with our clone address.

    A line that upstream has reworded is left alone: a stale line is better than a
    failed publish.
    """
    lines = []
    for line in text.splitlines(keepends=True):
        if line.startswith(_UPSTREAM_BADGES) and "minibwa" in line:
            continue
        if line.rstrip() in (_UPSTREAM_CLONE, f"{_UPSTREAM_CLONE}.git"):
            line = line.replace(_UPSTREAM_CLONE, _FORK_CLONE)
        lines.append(line)
    return "".join(lines)


def update_readme(text: str, manifest: Manifest, benchmark: Benchmark | None = None) -> str:
    """The README `text` with the distribution's block, badges and clone address.

    The block is delimited, so rendering again replaces it. `benchmark` holds the newest
    release's numbers, if any release has been measured.

    Raises `ReadmeError` unless there are no markers or exactly one well-ordered pair.
    Rewriting around a damaged block could delete upstream's text.
    """
    parts = [BADGES, render_digest(manifest)]
    if benchmark:
        parts += ["", render_benchmark(benchmark)]
    block = "\n".join([BLOCK_BEGIN, *parts, BLOCK_END])

    counts = (text.count(BLOCK_BEGIN), text.count(BLOCK_END))
    if counts == (1, 1) and text.index(BLOCK_BEGIN) < text.index(BLOCK_END):
        head, _, rest = text.partition(BLOCK_BEGIN)
        tail = rest.partition(BLOCK_END)[2]
        return f"{_for_this_fork(head)}{block}{_for_this_fork(tail)}"
    if counts != (0, 0):
        raise ReadmeError(
            f"README.md: expected one {BLOCK_BEGIN} ... {BLOCK_END} pair in that order, "
            f"found {counts[0]} begin and {counts[1]} end marker(s); repair it by hand"
        )

    # First insertion: after the title line if there is one, else at the top.
    lines = _for_this_fork(text).splitlines(keepends=True)
    at = 1 if lines and lines[0].startswith("#") else 0
    return "".join(lines[:at]) + f"\n{block}\n\n" + "".join(lines[at:])
