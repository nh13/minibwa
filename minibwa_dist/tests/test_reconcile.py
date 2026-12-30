"""Comparing recorded upstream statuses with live PR states."""

from __future__ import annotations

import pytest

from minibwa_dist.manifest import Feature, Manifest, Upstream, Withdrawn
from minibwa_dist.reconcile import StatusChange, nomination_candidates, reconcile


def _feature(name: str, status: str, pr: int | None = None, *, offer: bool = True) -> Feature:
    return Feature(
        name=name,
        output="identical",
        summary=name,
        upstream=Upstream(status=status, pr=pr),
        upstreamable=offer,
    )


@pytest.mark.parametrize(
    ("recorded", "live", "implied"),
    [
        ("open", "merged", "merged"),
        ("open", "closed", "rejected"),
        ("rejected", "open", "open"),
        ("rejected", "closed", None),
        ("open", "open", None),
        ("open", "something-new", None),
    ],
)
def test_reconcile_reports_only_disagreements(
    recorded: str, live: str, implied: str | None
) -> None:
    manifest = Manifest(features=(_feature("a", recorded, 33),), withdrawn=())
    expected = [StatusChange("a", recorded, implied)] if implied else []
    assert reconcile(manifest, {33: live}) == expected


def test_reconcile_leaves_features_without_a_known_pr_alone() -> None:
    manifest = Manifest(
        features=(_feature("a", "unsubmitted"), _feature("b", "open", 7)), withdrawn=()
    )
    assert reconcile(manifest, {33: "merged"}) == []


def test_nominations_exclude_tooling_offered_and_withdrawn_work() -> None:
    manifest = Manifest(
        features=(
            _feature("tooling", "unsubmitted", offer=False),
            _feature("fresh", "unsubmitted"),
            _feature("declined", "rejected", 1),
        ),
        withdrawn=(Withdrawn(name="disproven", branch="b", report="r", summary="s"),),
    )
    assert nomination_candidates(manifest) == ["fresh"]
