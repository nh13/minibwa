"""Tests for generated documentation."""

from __future__ import annotations

import re
from datetime import date
from pathlib import Path

import pytest

from minibwa_dist.bench import Benchmark
from minibwa_dist.manifest import (
    VALID_KINDS,
    VALID_TRIGGERS,
    WITHDRAWN_FILE,
    Feature,
    Manifest,
    Upstream,
    Withdrawn,
    parse_withdrawn,
)
from minibwa_dist.render import (
    BLOCK_BEGIN,
    BLOCK_END,
    render_features,
    render_features_page,
    render_release_notes,
    update_readme,
)

ROOT = Path(__file__).parents[2]
NEW = Upstream(status="unsubmitted")
BASE = "b" * 40


def _conditional(name: str, trigger: str | None, **fields: object) -> Feature:
    kind = None if trigger is None else "fix"
    title = None if trigger is None else f"Title of {name}"
    return Feature(
        name=name,
        output="conditional",
        summary=f"about {name}",
        upstream=NEW,
        condition=f"when {name}",
        negative="n",
        title=title,
        kind=kind,
        trigger=trigger,
        **fields,
    )


MANIFEST = Manifest(
    features=(
        Feature(
            name="inline-appenders",
            output="identical",
            summary="Inline SAM/PAF appenders.",
            upstream=Upstream(status="rejected", pr=32),
            title="Faster formatting",
            kind="speed",
        ),
        Feature(
            name="exit-code",
            output="identical",
            summary="exit 1 on errors",
            upstream=Upstream(status="open", pr=5),
            title="Exit codes",
            kind="fix",
            behaviour="A full disk | quota fails",
            restore="`--old`.",
            options=("--strict",),
        ),
        _conditional("opt", "new-option", options=("-L", "--alt")),
        _conditional("edge", "stock-error"),
        _conditional(
            "tags", "default", options=("--tags",), restore="`--tags=none`", behaviour="more memory"
        ),
    ),
    withdrawn=(
        Withdrawn(
            name="pe-mapq",
            branch="fix/pe-mapq-low-copy-repeats",
            report="reports/negative.md",
            summary="dominated by thresholding",
        ),
        Withdrawn(name="closed", pr=51, summary="closed without merging"),
    ),
)
BENCH = Benchmark(
    version="0.7-r429-nh13.1",
    measured=date(2027, 1, 15),
    commit="a" * 40,
    setup="hg38, -t 16",
    columns=("reads", "arm64"),
    rows=(("WGS", "1.73x"),),
)


def _sections(page: str) -> dict[str, str]:
    """The text under each `## ` heading."""
    chunks = page.split("\n## ")[1:]
    return {title: body for title, _, body in (c.partition("\n") for c in chunks)}


def test_each_feature_is_listed_once_in_the_group_it_belongs_to() -> None:
    sections = _sections(render_features_page(MANIFEST, BASE))
    assert list(sections) == [
        "Output differs with no new option",
        "Output differs only where stock is wrong",
        "Output differs only with a new option",
        "Same output, faster",
        "Same output, other changes",
        "Tried and not shipped",
    ]
    where = {
        f.name: [t for t, s in sections.items() for _ in range(s.count(f"`{f.name}`"))]
        for f in MANIFEST.features
    }
    assert where == {
        "tags": ["Output differs with no new option"],
        "edge": ["Output differs only where stock is wrong"],
        "opt": ["Output differs only with a new option"],
        "inline-appenders": ["Same output, faster"],
        "exit-code": ["Same output, other changes"],
    }


def test_every_combination_of_settings_is_in_exactly_one_group() -> None:
    """A feature in no group would be left out of both pages without a word."""
    features = [
        Feature(name=f"i-{k}", output="identical", summary="s", upstream=NEW, kind=k)
        for k in (None, *sorted(VALID_KINDS))
    ]
    features += [_conditional(f"c-{t}", t) for t in (None, *sorted(VALID_TRIGGERS))]
    features += [Feature(name="loud", output="changes-output", summary="s", upstream=NEW)]
    manifest = Manifest(tuple(features), ())
    page = render_features(manifest)
    assert {f.name: page.count(f"`{f.name}`") for f in features} == {f.name: 1 for f in features}
    counts = re.findall(r"^> - .*:\*\* (\d+) changes?\.$", update_readme("", manifest), re.M)
    assert sum(map(int, counts)) == len(features)


def test_the_page_names_the_stock_version_it_compares_with() -> None:
    page = render_features_page(MANIFEST, BASE)
    assert f"[lh3/minibwa@bbbbbbb](https://github.com/lh3/minibwa/commit/{BASE})" in page
    assert "plus 5 changes." in page


def test_a_difference_says_when_it_applies_and_how_to_avoid_it() -> None:
    text = render_features(MANIFEST)
    assert "### Title of tags\n\nabout tags.\n" in text
    assert "- **Differs when:** when tags\n" in text
    assert "- **Stock's output:** `--tags=none`\n" in text
    assert "- **Options:** `-L`, `--alt`\n" in text
    assert "- **Also:** more memory\n" in text
    assert "- **Feature:** `tags`; upstream: no PR of its own\n" in text


def test_a_change_that_is_not_a_speedup_is_not_called_faster() -> None:
    faster, _, other = render_features(MANIFEST).partition("\n## Same output, other changes\n")
    assert "Faster formatting" in faster and "Exit codes" not in faster
    row = next(line for line in other.splitlines() if "Exit codes" in line)
    assert (
        r"A full disk \| quota fails. Options: `--strict`. For stock's behaviour: `--old`. |" in row
    )
    assert row.endswith("[lh3/minibwa#5](https://github.com/lh3/minibwa/pull/5), open |")
    assert "Inline SAM/PAF appenders. | [lh3/minibwa#32]" in faster and ", declined |" in faster


def test_a_feature_without_the_new_fields_is_still_listed_honestly() -> None:
    """Features keep their old settings files until each one is sorted."""
    plain = Feature(name="old", output="identical", summary="s", upstream=NEW)
    text = render_features(Manifest((plain, _conditional("unsorted", None)), ()))
    assert "## Output can differ, not sorted yet" in text and "when unsorted" in text
    assert "Output differs" not in text
    assert "`old`" in text.partition("\n## Same output, not sorted yet\n")[2]
    assert "faster" not in text
    readme = update_readme("# m\n", Manifest((plain, _conditional("unsorted", None)), ()))
    assert "plus 2 changes" in readme and "faster" not in readme
    assert "**Output can differ, not sorted yet:** 1 change." in readme
    assert ">\n>\n" not in readme


def test_output_that_always_changes_is_in_the_first_group() -> None:
    loud = Feature(name="loud", output="changes-output", summary="s", upstream=NEW)
    assert "## Output differs with no new option" in render_features(Manifest((loud,), ()))


def test_withdrawn_ideas_link_their_evidence() -> None:
    text = _sections(render_features_page(MANIFEST, BASE))["Tried and not shipped"]
    assert "[`reports/negative.md`](reports/negative.md)" in text
    assert "https://github.com/nh13/minibwa/tree/fix/pe-mapq-low-copy-repeats" in text
    assert "dominated by thresholding" in text
    assert "[nh13/minibwa#51](https://github.com/nh13/minibwa/pull/51)" in text


def test_the_reports_named_by_withdrawn_ideas_exist() -> None:
    entries = parse_withdrawn((ROOT / WITHDRAWN_FILE).read_text())
    assert entries
    assert [e.report for e in entries if e.report and not (ROOT / e.report).is_file()] == []


def test_release_notes_for_an_untagged_base_link_the_commit() -> None:
    """There is no upstream release page for an untagged commit, so the header
    must point at the commit and say which tag it follows.
    """
    sha = "74bdd485f2517fdd322faa1fd8eb36ecf297743d"
    notes = render_release_notes(
        MANIFEST, "- r427: fixed a bug (74bdd48)", "v0.7", upstream_ref=sha
    )
    assert f"https://github.com/lh3/minibwa/commit/{sha}" in notes
    assert "lh3/minibwa@74bdd48" in notes
    assert "## Upstream changes since v0.7" in notes
    assert "## Upstream release notes" not in notes
    assert "- r427: fixed a bug (74bdd48)" in notes


def test_release_notes_hold_the_numbers_and_every_feature() -> None:
    notes = render_release_notes(MANIFEST, "notes", "v0.6", benchmark=BENCH)
    assert notes.startswith(
        "Downstream build of [lh3/minibwa v0.6](https://github.com/lh3/minibwa/releases/tag/v0.6)."
    )
    assert "## Upstream release notes" in notes
    assert notes.index("| WGS | 1.73x |") < notes.index("## Upstream release notes")
    added = notes.partition("\n## Added by this distribution\n")[2]
    assert "\n### Output differs with no new option\n" in added and "\n## " not in added
    assert all(f"`{f.name}`" in added for f in MANIFEST.features)


def test_update_readme_replaces_the_block_and_keeps_upstream_prose() -> None:
    once = update_readme("# minibwa\n\nUpstream prose.\n", MANIFEST, BENCH)
    assert once.startswith("# minibwa\n")
    assert "downstream build" in once
    assert once.endswith("Upstream prose.\n")
    assert update_readme(once, MANIFEST, BENCH) == once
    assert "1.73x" not in update_readme(once, MANIFEST)


def test_the_readme_sums_up_the_changes() -> None:
    text = update_readme("", MANIFEST)
    assert "plus 5 changes" in text
    assert "Open as upstream PRs: 1. Declined upstream: 1. With no upstream PR of" in text
    assert "their own: 3." in text
    assert "**Same output, faster:** 1 change." in text
    assert "**New options:** `--alt`, `-L`, `--strict`, `--tags`." in text
    assert "(FEATURES.md)" in text


def test_the_readme_counts_the_ways_output_can_differ() -> None:
    triggers = ["default", "default", "default", "stock-error", "stock-error", "new-option"]
    features = tuple(_conditional(f"f{i}", t) for i, t in enumerate(triggers))
    text = update_readme("", Manifest(features, ()))
    assert "**Output differs with no new option:** 3 changes." in text
    assert "**Output differs only where stock is wrong:** 2 changes." in text
    assert "**Output differs only with a new option:** 1 change." in text


def test_options_that_differ_only_in_case_have_a_fixed_order() -> None:
    feature = _conditional("f", "new-option", options=("-l", "-a", "--a", "-L"))
    assert "`--a`, `-a`, `-L`, `-l`." in update_readme("", Manifest((feature,), ()))


def test_the_readme_labels_the_numbers_with_the_release_they_describe() -> None:
    text = update_readme("# minibwa\n", MANIFEST, BENCH)
    assert "**Speed of release `v0.7-r429-nh13.1`**" in text
    assert "| reads | arm64 |" in text and "hg38, -t 16." in text
    assert "Measured 2027-01-15 on `aaaaaaa`" in text
    assert "Speed of release" not in update_readme("# minibwa\n", MANIFEST)


def test_the_real_readme_sends_readers_to_the_fork() -> None:
    """Fails when upstream rewords a line that publishing should replace."""
    original = (ROOT / "README.md").read_text()
    text = update_readme(original, MANIFEST)
    assert "git clone https://github.com/nh13/minibwa\n" in text
    assert "git clone https://github.com/lh3/minibwa" not in text
    badges = [line for line in text.splitlines() if line.startswith("[![")]
    assert [b[3 : b.index("]")] for b in badges] == [
        "Release",
        "Build and comparison with stock",
        "preprint",
    ]
    assert len(text) - len(original) < 3000, "the block is meant to stay short"


def test_upstream_prose_about_its_own_repository_is_left_alone() -> None:
    line = "See https://github.com/lh3/minibwa or git clone https://github.com/lh3/minibwa-data\n"
    assert update_readme(line, MANIFEST).endswith(line)


@pytest.mark.parametrize(
    ("text", "found"),
    [
        (f"{BLOCK_BEGIN}\nno end\n", "1 begin and 0 end"),
        (f"no begin\n{BLOCK_END}\n", "0 begin and 1 end"),
        (f"A\n{BLOCK_END}\nB\n{BLOCK_BEGIN}\nC\n", "in that order"),
        (f"{BLOCK_BEGIN}\n{BLOCK_END}\n" * 2, "2 begin and 2 end"),
    ],
)
def test_update_readme_refuses_a_damaged_block(text: str, found: str) -> None:
    """Rewriting around one could delete upstream's prose or leave a stale copy behind."""
    with pytest.raises(ValueError, match=found):
        update_readme(text, MANIFEST)
