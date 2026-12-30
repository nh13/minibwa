"""Compare what the settings files say about upstream with the live PR states.

Report only. A stale status is corrected by a normal fix to the feature, and a feature
that upstream took is removed from the stack; both change commits, so a person does them.
"""

from __future__ import annotations

from dataclasses import dataclass

from minibwa_dist.manifest import Manifest

# GitHub PR state -> the recorded status it implies. `merged` is never a recorded
# status: it means the feature should leave the stack.
_PR_STATE_TO_STATUS = {"open": "open", "merged": "merged", "closed": "rejected"}


@dataclass(frozen=True)
class StatusChange:
    """A recorded status that no longer matches the PR."""

    feature: str
    old: str
    new: str


def reconcile(manifest: Manifest, pr_states: dict[int, str]) -> list[StatusChange]:
    """Recorded statuses that disagree with the live PR states.

    `pr_states` maps an upstream PR number to "open", "merged" or "closed". Features
    with no PR, or whose PR is not in the mapping, are left alone.
    """
    changes: list[StatusChange] = []
    for feature in manifest.features:
        pr = feature.upstream.pr
        implied = _PR_STATE_TO_STATUS.get(pr_states.get(pr, "")) if pr is not None else None
        if implied is not None and implied != feature.upstream.status:
            changes.append(
                StatusChange(feature=feature.name, old=feature.upstream.status, new=implied)
            )
    return changes


def nomination_candidates(manifest: Manifest) -> list[str]:
    """Features never offered upstream and worth offering.

    Withdrawn work is not in `features`, so it can never be nominated.
    """
    return [
        f.name for f in manifest.features if f.upstream.status == "unsubmitted" and f.upstreamable
    ]
