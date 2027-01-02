"""What the distribution contains: one settings file per feature.

`minibwa_dist/features/<name>.toml` describes one feature and travels in that
feature's own commit, so adding or removing the commit adds or removes the feature.
`minibwa_dist/withdrawn.toml` records the ideas that were tried and rejected.

Validation is strict: a file that loads needs no further checks downstream.
"""

from __future__ import annotations

import re
import tomllib
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

PACKAGE = "minibwa_dist"
FEATURES_DIR = f"{PACKAGE}/features"
WITHDRAWN_FILE = f"{PACKAGE}/withdrawn.toml"

VALID_STATUSES = frozenset({"unsubmitted", "open", "rejected"})
VALID_OUTPUTS = frozenset({"identical", "conditional", "changes-output"})
VALID_KINDS = frozenset({"speed", "fix", "option", "tooling"})
# Why the output of a `conditional` feature differs from stock's:
#   default      ordinary use, with no option of this distribution
#   stock-error  stock mishandles that case: a wrong number, lost reads or a crash
#   new-option   someone passed an option that only this distribution has
VALID_TRIGGERS = frozenset({"default", "stock-error", "new-option"})
MAX_TITLE = 80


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
    # What FEATURES.md needs to sort and describe the feature. `title` and `kind` come
    # together, and a `conditional` feature with them needs `trigger` too.
    title: str | None = None
    kind: str | None = None
    trigger: str | None = None
    # Command-line options the feature adds.
    options: tuple[str, ...] = ()
    # How to get stock's output or behaviour back, if there is a way.
    restore: str | None = None
    # What differs apart from the records: exit status, memory, defaults.
    behaviour: str | None = None


@dataclass(frozen=True)
class Withdrawn:
    """An idea investigated and not shipped.

    `report` is a file in this repository and `pr` a PR on the fork. At least one of them
    is given, so that the reader can check the summary. `branch` is kept for as long as
    the entry names it.
    """

    name: str
    summary: str
    branch: str | None = None
    report: str | None = None
    pr: int | None = None


@dataclass(frozen=True)
class Manifest:
    """Every feature in stack order, and everything withdrawn."""

    features: tuple[Feature, ...]
    withdrawn: tuple[Withdrawn, ...]


_FEATURE_KEYS = frozenset(Feature.__dataclass_fields__) - {"name"}
_OPTIONAL_TEXT = (
    "condition",
    "negative",
    "title",
    "kind",
    "trigger",
    "restore",
    "behaviour",
)
_UPSTREAM_KEYS = frozenset(Upstream.__dataclass_fields__)
_WITHDRAWN_KEYS = frozenset(Withdrawn.__dataclass_fields__)


def load_toml(text: str, where: str) -> dict[str, object]:
    """`text` as a table. Raises `ManifestError`, naming `where`."""
    try:
        return tomllib.loads(text)
    except tomllib.TOMLDecodeError as exc:
        raise ManifestError(f"{where}: not valid TOML: {exc}") from exc


def required_text(table: Mapping[str, object], key: str, where: str) -> str:
    """The string under `key` on one line. Raises `ManifestError` if it is missing or blank."""
    value = table.get(key)
    if not isinstance(value, str) or not value.strip():
        raise ManifestError(f"{where}: '{key}' must be a non-empty string")
    return " ".join(value.split())


def known_keys(table: Mapping[str, object], keys: frozenset[str], where: str) -> None:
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


def _is_option(value: object) -> bool:
    return (
        isinstance(value, str) and re.fullmatch(r"-[A-Za-z]|--[a-z][a-z0-9-]*", value) is not None
    )


def _check_description(
    fields: Mapping[str, str], output: str, has_options: bool, where: str
) -> None:
    """Check the fields that place a feature in FEATURES.md. Raises `ManifestError`."""
    kind, trigger = fields.get("kind"), fields.get("trigger")
    if kind is not None and kind not in VALID_KINDS:
        raise ManifestError(f"{where}: unknown kind '{kind}'")
    if trigger is not None and trigger not in VALID_TRIGGERS:
        raise ManifestError(f"{where}: unknown trigger '{trigger}'")
    if len(fields.get("title", "")) > MAX_TITLE:
        raise ManifestError(f"{where}: 'title' is longer than {MAX_TITLE} characters")
    if ("title" in fields) != (kind is not None):
        raise ManifestError(f"{where}: 'title' and 'kind' must be given together")
    if trigger is not None and output != "conditional":
        raise ManifestError(f"{where}: 'trigger' is only for output='conditional'")
    if output == "conditional" and (kind is None) != (trigger is None):
        raise ManifestError(
            f"{where}: a conditional feature gives 'title', 'kind' and 'trigger' together"
        )
    if trigger == "new-option" and not has_options:
        raise ManifestError(f"{where}: trigger='new-option' must name the option in 'options'")


def parse_feature(name: str, text: str) -> Feature:
    """Parse the settings of the feature called `name`. Raises `ManifestError`."""
    where = f"feature '{name}'"
    table = load_toml(text, where)
    known_keys(table, _FEATURE_KEYS, where)

    upstream = table.get("upstream")
    if not isinstance(upstream, dict):
        raise ManifestError(f"{where}: 'upstream' must be a table")
    known_keys(upstream, _UPSTREAM_KEYS, f"{where}: upstream")
    status = required_text(upstream, "status", where)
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

    output = required_text(table, "output", where)
    if output not in VALID_OUTPUTS:
        raise ManifestError(f"{where}: unknown output class '{output}'")
    optional = {k: required_text(table, k, where) for k in _OPTIONAL_TEXT if k in table}
    if output == "conditional" and not {"condition", "negative"} <= optional.keys():
        # Nothing runs these strings. They tell a reader which negative case the
        # default-flags comparison is standing in for.
        raise ManifestError(f"{where}: output='conditional' requires 'condition' and 'negative'")
    options = table.get("options", [])
    if not isinstance(options, list) or not all(map(_is_option, options)):
        raise ManifestError(f"{where}: 'options' must be a list of options, such as \"--alt\"")
    _check_description(optional, output, bool(options), where)
    tests = table.get("tests", [])
    if not isinstance(tests, list) or not all(map(_is_pattern, tests)):
        raise ManifestError(f"{where}: 'tests' must be a list of patterns relative to the repo")
    upstreamable = table.get("upstreamable", True)
    if not isinstance(upstreamable, bool):
        raise ManifestError(f"{where}: 'upstreamable' must be true or false")
    return Feature(
        name=name,
        output=output,
        summary=required_text(table, "summary", where),
        upstream=Upstream(status=status, pr=pr),
        tests=tuple(tests),
        upstreamable=upstreamable,
        options=tuple(options),
        **optional,
    )


def parse_withdrawn(text: str) -> tuple[Withdrawn, ...]:
    """Parse `withdrawn.toml`. Raises `ManifestError`."""
    table = load_toml(text, "withdrawn.toml")
    known_keys(table, frozenset({"withdrawn"}), "withdrawn.toml")
    entries = table.get("withdrawn", [])
    if not isinstance(entries, list) or not all(isinstance(e, dict) for e in entries):
        raise ManifestError("withdrawn.toml: 'withdrawn' must be a list of tables")
    return tuple(_withdrawn(entry) for entry in entries)


def _withdrawn(entry: Mapping[str, object]) -> Withdrawn:
    known_keys(entry, _WITHDRAWN_KEYS, "withdrawn.toml")
    name = required_text(entry, "name", "withdrawn.toml")
    where = f"withdrawn.toml: '{name}'"
    pr = entry.get("pr")
    if pr is not None and type(pr) is not int:
        raise ManifestError(f"{where}: 'pr' must be a number")
    if pr is None and "report" not in entry:
        raise ManifestError(f"{where}: needs a 'report' or a 'pr' that backs the summary")
    return Withdrawn(
        name=name,
        summary=required_text(entry, "summary", where),
        pr=pr,
        **{k: required_text(entry, k, where) for k in ("branch", "report") if k in entry},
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
