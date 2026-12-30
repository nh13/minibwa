"""What the distribution contains: one settings file per feature.

`minibwa_dist/features/<name>.toml` describes one feature and travels in that
feature's own commit, so adding or removing the commit adds or removes the feature.
`minibwa_dist/withdrawn.toml` records the ideas that were tried and rejected.

Validation is strict: a file that loads needs no further checks downstream.
"""

from __future__ import annotations

import tomllib
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

PACKAGE = "minibwa_dist"
FEATURES_DIR = f"{PACKAGE}/features"
WITHDRAWN_FILE = f"{PACKAGE}/withdrawn.toml"

VALID_STATUSES = frozenset({"unsubmitted", "open", "rejected"})
VALID_OUTPUTS = frozenset({"identical", "conditional", "changes-output"})


class ManifestError(ValueError):
    """A settings file is malformed or inconsistent."""


@dataclass(frozen=True)
class Upstream:
    """Where a feature stands with upstream."""

    status: str
    pr: int | None = None


@dataclass(frozen=True)
class Feature:
    """One feature of the distribution."""

    name: str
    output: str
    summary: str
    upstream: Upstream
    condition: str | None = None
    negative: str | None = None
    # Shell test suites, as glob patterns. They cover what the byte-identity gate
    # cannot: paths that change the output on purpose.
    tests: tuple[str, ...] = ()
    # False for work that upstream should never be offered, such as this tooling.
    upstreamable: bool = True


@dataclass(frozen=True)
class Withdrawn:
    """An idea investigated and deliberately not shipped."""

    name: str
    branch: str
    report: str
    summary: str


@dataclass(frozen=True)
class Manifest:
    """Every feature in stack order, and everything withdrawn."""

    features: tuple[Feature, ...]
    withdrawn: tuple[Withdrawn, ...]


_FEATURE_KEYS = frozenset(
    {"output", "summary", "upstream", "condition", "negative", "tests", "upstreamable"}
)
_UPSTREAM_KEYS = frozenset(Upstream.__dataclass_fields__)
_WITHDRAWN_KEYS = frozenset(Withdrawn.__dataclass_fields__)


def _load_toml(text: str, where: str) -> dict[str, object]:
    try:
        return tomllib.loads(text)
    except tomllib.TOMLDecodeError as exc:
        raise ManifestError(f"{where}: not valid TOML: {exc}") from exc


def _text(table: Mapping[str, object], key: str, where: str) -> str:
    value = table.get(key)
    if not isinstance(value, str) or not value:
        raise ManifestError(f"{where}: '{key}' must be a non-empty string")
    return value


def _known(table: Mapping[str, object], keys: frozenset[str], where: str) -> None:
    """Refuse other keys. A misspelt one would silently turn off whatever it configures."""
    if unknown := sorted(table.keys() - keys):
        raise ManifestError(f"{where}: unknown key(s): {', '.join(unknown)}")


def _is_pattern(value: object) -> bool:
    """True for a path relative to the checkout that `Path.glob` accepts."""
    if not isinstance(value, str):
        return False
    path = PurePosixPath(value)
    whole = all(part == "**" or "**" not in part for part in path.parts)
    return bool(path.parts) and not path.is_absolute() and whole


def parse_feature(name: str, text: str) -> Feature:
    """Parse the settings of the feature called `name`. Raises `ManifestError`."""
    where = f"feature '{name}'"
    table = _load_toml(text, where)
    _known(table, _FEATURE_KEYS, where)

    upstream = table.get("upstream")
    if not isinstance(upstream, dict):
        raise ManifestError(f"{where}: 'upstream' must be a table")
    _known(upstream, _UPSTREAM_KEYS, f"{where}: upstream")
    status = _text(upstream, "status", where)
    if status not in VALID_STATUSES:
        raise ManifestError(
            f"{where}: unknown status '{status}'; a feature that upstream took, or that "
            "was withdrawn, leaves the stack"
        )
    pr = upstream.get("pr")
    if pr is not None and type(pr) is not int:
        raise ManifestError(f"{where}: 'pr' must be a number")
    if status == "open" and pr is None:
        raise ManifestError(f"{where}: status 'open' needs the number of the PR, 'pr'")

    output = _text(table, "output", where)
    if output not in VALID_OUTPUTS:
        raise ManifestError(f"{where}: unknown output class '{output}'")
    optional = {k: _text(table, k, where) for k in ("condition", "negative") if k in table}
    if output == "conditional" and not {"condition", "negative"} <= optional.keys():
        # Nothing runs these strings. They tell a reader which negative case the
        # default-flags comparison is standing in for.
        raise ManifestError(f"{where}: output='conditional' requires 'condition' and 'negative'")
    tests = table.get("tests", [])
    if not isinstance(tests, list) or not all(map(_is_pattern, tests)):
        raise ManifestError(f"{where}: 'tests' must be a list of patterns relative to the repo")
    upstreamable = table.get("upstreamable", True)
    if not isinstance(upstreamable, bool):
        raise ManifestError(f"{where}: 'upstreamable' must be true or false")
    return Feature(
        name=name,
        output=output,
        summary=_text(table, "summary", where),
        upstream=Upstream(status=status, pr=pr),
        tests=tuple(tests),
        upstreamable=upstreamable,
        **optional,
    )


def parse_withdrawn(text: str) -> tuple[Withdrawn, ...]:
    """Parse `withdrawn.toml`. Raises `ManifestError`."""
    table = _load_toml(text, "withdrawn.toml")
    _known(table, frozenset({"withdrawn"}), "withdrawn.toml")
    entries = table.get("withdrawn", [])
    if not isinstance(entries, list) or not all(isinstance(e, dict) for e in entries):
        raise ManifestError("withdrawn.toml: 'withdrawn' must be a list of tables")
    for entry in entries:
        _known(entry, _WITHDRAWN_KEYS, "withdrawn.toml")
    return tuple(
        Withdrawn(**{k: _text(e, k, "withdrawn.toml") for k in _WITHDRAWN_KEYS}) for e in entries
    )


def build_manifest(features: Iterable[Feature], withdrawn: Iterable[Withdrawn]) -> Manifest:
    """Combine the parsed files, refusing a name that is both shipped and withdrawn."""
    manifest = Manifest(features=tuple(features), withdrawn=tuple(withdrawn))
    names = [item.name for item in (*manifest.features, *manifest.withdrawn)]
    if repeated := sorted({n for n in names if names.count(n) > 1}):
        raise ManifestError(f"name used more than once: {', '.join(repeated)}")
    return manifest


def load_manifest(root: Path, order: Iterable[str] | None = None) -> Manifest:
    """Load the settings from the checkout at `root`.

    Files carry no order, so features come back sorted by name unless `order`, the
    stack's own list, is given. It must then name exactly the features present.
    """
    files = {p.stem: p for p in (root / FEATURES_DIR).glob("*.toml")}
    names = sorted(files) if order is None else list(order)
    if sorted(names) != sorted(files):
        raise ManifestError(
            f"{FEATURES_DIR} does not match the recorded features: "
            f"{', '.join(sorted(set(names) ^ set(files)))}"
        )
    return build_manifest(
        (parse_feature(n, files[n].read_text()) for n in names),
        parse_withdrawn((root / WITHDRAWN_FILE).read_text()),
    )
