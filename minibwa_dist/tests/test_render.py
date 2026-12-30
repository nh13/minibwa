"""Tests for generated documentation."""

import pytest

from minibwa_dist.manifest import Feature, Manifest, Upstream, Withdrawn
from minibwa_dist.render import (
    BLOCK_BEGIN,
    BLOCK_END,
    render_cta,
    render_feature_table,
    render_graveyard,
    render_release_notes,
    update_readme,
)


def _cta(features: str) -> str:
    """A minimal benchmark artifact in the format the bench harness emits."""
    return (
        f"<!-- CTA:FEATURES {features} -->\n"
        "<!-- CTA:MEASURED 2026-09-06 -->\n"
        "## ⚡ Faster than stock\n\nup to 1.23× faster\n"
    )


MANIFEST = Manifest(
    features=(
        Feature(
            name="inline-appenders",
            output="identical",
            summary="inline SAM/PAF appenders",
            upstream=Upstream(status="rejected", pr=32),
        ),
    ),
    withdrawn=(
        Withdrawn(
            name="pe-mapq",
            branch="fix/pe-mapq-low-copy-repeats",
            report="reports/negative.md",
            summary="dominated by thresholding",
        ),
    ),
)


def test_feature_table_links_the_upstream_pr() -> None:
    table = render_feature_table(MANIFEST)
    assert "inline-appenders" in table
    assert "lh3/minibwa#32" in table
    assert "rejected" in table


def test_graveyard_names_the_report() -> None:
    text = render_graveyard(MANIFEST)
    assert "reports/negative.md" in text
    assert "pe-mapq" in text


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


def test_release_notes_for_a_tag_are_unchanged_by_the_untagged_path() -> None:
    notes = render_release_notes(MANIFEST, "notes", "v0.6")
    assert notes.startswith(
        "Downstream build of [lh3/minibwa v0.6](https://github.com/lh3/minibwa/releases/tag/v0.6)."
    )
    assert "## Upstream release notes" in notes


def test_update_readme_replaces_the_block_and_keeps_upstream_prose() -> None:
    once = update_readme("# minibwa\n\nUpstream prose.\n", MANIFEST)
    assert once.startswith("# minibwa\n")
    assert "downstream build" in once and "inline-appenders" in once
    assert once.endswith("Upstream prose.\n")
    assert update_readme(once, MANIFEST) == once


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


def test_render_cta_shows_numbers_when_features_match() -> None:
    # MANIFEST's only feature is inline-appenders.
    art = _cta("inline-appenders")
    out = render_cta(art, MANIFEST)
    assert out.startswith("## ⚡ Faster than stock")
    assert "1.23× faster" in out
    assert "CTA:FEATURES" not in out, "the machine header must not leak into the README"


def test_render_cta_hides_on_feature_drift() -> None:
    """The measured set (a different feature) no longer matches -> hard-hide."""
    art = _cta("some-other-feature")
    out = render_cta(art, MANIFEST)
    assert "hidden pending re-measurement" in out
    assert "2026-09-06" in out
    assert "1.23×" not in out, "stale numbers must not show"


def test_update_readme_puts_the_benchmark_above_the_banner() -> None:
    text = update_readme("# minibwa\n", MANIFEST, _cta("inline-appenders"))
    assert text.index("Faster than stock") < text.index("downstream build")
    assert "⚡" not in update_readme("# minibwa\n", MANIFEST)


def test_graveyard_says_the_report_is_not_in_the_repository() -> None:
    """The paths name the maintainer's own notes, which never travel with `dist`;
    GRAVEYARD.md ships on the public default branch and used to read as if a
    reader could open them.
    """
    text = render_graveyard(MANIFEST)
    assert "not part of this repository" in text
