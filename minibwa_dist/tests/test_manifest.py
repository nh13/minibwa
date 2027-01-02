"""Parsing the per-feature settings files."""

from __future__ import annotations

from pathlib import Path

import pytest

from minibwa_dist.manifest import (
    FEATURES_DIR,
    WITHDRAWN_FILE,
    Feature,
    ManifestError,
    Upstream,
    build_manifest,
    load_manifest,
    parse_feature,
    parse_withdrawn,
)

MINIMAL = 'output = "identical"\nsummary = "s"\nupstream = { status = "unsubmitted" }\n'
SORTED = (
    MINIMAL.replace("identical", "conditional")
    + 'condition = "c"\nnegative = "n"\ntitle = "t"\nkind = "fix"\ntrigger = "default"\n'
)
WITHDRAWN = '[[withdrawn]]\nname = "old"\nbranch = "b"\nreport = "r"\nsummary = "s"\n'


def test_a_minimal_feature_gets_the_defaults() -> None:
    assert parse_feature("a", MINIMAL) == Feature(
        name="a", output="identical", summary="s", upstream=Upstream(status="unsubmitted")
    )


def test_every_field_is_read() -> None:
    text = (
        'output = "conditional"\nsummary = "s"\ncondition = "-L is set"\nnegative = "no -L"\n'
        'title = "t"\nkind = "option"\ntrigger = "new-option"\noptions = ["-L", "--alt"]\n'
        'restore = "leave it out"\nbehaviour = "slower"\n'
        'tests = ["test/x/*.sh"]\nupstreamable = false\nupstream = { status = "open", pr = 7 }\n'
    )
    assert parse_feature("a", text) == Feature(
        name="a",
        output="conditional",
        summary="s",
        upstream=Upstream(status="open", pr=7),
        condition="-L is set",
        negative="no -L",
        tests=("test/x/*.sh",),
        upstreamable=False,
        title="t",
        kind="option",
        trigger="new-option",
        options=("-L", "--alt"),
        restore="leave it out",
        behaviour="slower",
    )


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("output = ", "not valid TOML"),
        (MINIMAL.replace('summary = "s"\n', ""), "'summary' must be"),
        (MINIMAL.replace('"s"', '""'), "'summary' must be"),
        (MINIMAL.replace("identical", "same"), "unknown output class 'same'"),
        (MINIMAL.replace("identical", "conditional"), "requires 'condition' and 'negative'"),
        (MINIMAL.replace("unsubmitted", "merged"), "leaves the stack"),
        (MINIMAL.replace('{ status = "unsubmitted" }', '"open"'), "must be a table"),
        (MINIMAL.replace('"unsubmitted"', '"open", pr = "7"'), "'pr' must be a number"),
        (MINIMAL + 'upstreamable = "false"\n', "must be true or false"),
        (MINIMAL + 'tests = "test/x"\n', "must be a list of patterns"),
        (MINIMAL + 'test = "test/x"\n', "unknown key.*: test"),
        (MINIMAL + 'tests = ["/abs/*.sh"]\n', "must be a list of patterns"),
        (MINIMAL + 'tests = ["test/**.sh"]\n', "must be a list of patterns"),
        (MINIMAL + 'tests = ["."]\n', "must be a list of patterns"),
        (MINIMAL.replace('"unsubmitted"', '"rejected", prs = 7'), "upstream: unknown key.*: prs"),
        (MINIMAL.replace("unsubmitted", "open"), "needs the number of the PR"),
        (MINIMAL + 'title = "t"\n', "must be given together"),
        (MINIMAL + 'kind = "fix"\n', "must be given together"),
        (MINIMAL + f'title = "{"t" * 81}"\nkind = "fix"\n', "longer than 80"),
        (MINIMAL + 'title = "t"\nkind = "fix"\ntrigger = "default"\n', "only for output="),
        (MINIMAL + 'options = ["alt"]\n', "'options' must be"),
        (MINIMAL + 'options = "--alt"\n', "'options' must be"),
        (MINIMAL + 'behaviour = ""\n', "'behaviour' must be"),
        (SORTED.replace('"fix"', '"bug"'), "unknown kind 'bug'"),
        (SORTED.replace('"default"', '"always"'), "unknown trigger 'always'"),
        (SORTED.replace('trigger = "default"\n', ""), "'kind' and 'trigger' together"),
        (SORTED.replace('title = "t"\nkind = "fix"\n', ""), "'kind' and 'trigger' together"),
        (MINIMAL.replace('"s"', '" "'), "'summary' must be"),
        (MINIMAL.replace('"unsubmitted"', '"open", pr = true'), "'pr' must be a number"),
        (MINIMAL + 'options = ["--alt FILE"]\n', "'options' must be"),
        (SORTED.replace('"default"', '"new-option"'), "must name the option"),
    ],
)
def test_a_bad_feature_is_refused(text: str, message: str) -> None:
    with pytest.raises(ManifestError, match=message):
        parse_feature("a", text)


def test_text_is_put_on_one_line_and_a_title_can_have_80_characters() -> None:
    text = (
        MINIMAL.replace('"s"', '"""\nfirst\nsecond.\n"""') + f'title = "{"t" * 80}"\nkind = "fix"\n'
    )
    feature = parse_feature("a", text)
    assert (feature.summary, feature.title) == ("first second.", "t" * 80)


def test_withdrawn_entries_are_read_and_checked() -> None:
    assert [w.name for w in parse_withdrawn(WITHDRAWN)] == ["old"]
    assert parse_withdrawn("") == ()
    fork_pr = parse_withdrawn(WITHDRAWN.replace('branch = "b"\nreport = "r"', "pr = 5"))[0]
    assert (fork_pr.pr, fork_pr.branch, fork_pr.report) == (5, None, None)
    with pytest.raises(ManifestError, match="'pr' must be a number"):
        parse_withdrawn(WITHDRAWN + 'pr = "5"\n')
    with pytest.raises(ManifestError, match="'pr' must be a number"):
        parse_withdrawn(WITHDRAWN + "pr = true\n")
    with pytest.raises(ManifestError, match="needs a 'report' or a 'pr'"):
        parse_withdrawn(WITHDRAWN.replace('report = "r"\n', ""))
    with pytest.raises(ManifestError, match="unknown key.*: withdrawm"):
        parse_withdrawn(WITHDRAWN.replace("[[withdrawn", "[[withdrawm"))
    with pytest.raises(ManifestError, match="unknown key.*: why"):
        parse_withdrawn(WITHDRAWN + 'why = "x"\n')


def test_a_name_cannot_be_both_shipped_and_withdrawn() -> None:
    with pytest.raises(ManifestError, match="more than once: old"):
        build_manifest([parse_feature("old", MINIMAL)], parse_withdrawn(WITHDRAWN))


@pytest.fixture
def checkout(tmp_path: Path) -> Path:
    (tmp_path / FEATURES_DIR).mkdir(parents=True)
    for name in ("b", "a"):
        (tmp_path / FEATURES_DIR / f"{name}.toml").write_text(MINIMAL)
    (tmp_path / WITHDRAWN_FILE).write_text(WITHDRAWN)
    return tmp_path


def test_loading_a_checkout_uses_the_given_order(checkout: Path) -> None:
    assert [f.name for f in load_manifest(checkout).features] == ["a", "b"]
    assert [f.name for f in load_manifest(checkout, ["b", "a"]).features] == ["b", "a"]


def test_loading_refuses_an_order_that_does_not_match_the_files(checkout: Path) -> None:
    with pytest.raises(ManifestError, match="does not match.*: b, c"):
        load_manifest(checkout, ["a", "c"])
