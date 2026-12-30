"""Tests for the byte-identity output gates."""

import time
from pathlib import Path

import pytest

from minibwa_dist import gates
from minibwa_dist.gates import GateResult, run_feature_suites, run_gates, sam_digest
from minibwa_dist.manifest import Feature, Manifest, Upstream
from minibwa_dist.tests.conftest import stub_aligner


def _sam(path: Path, *lines: str) -> Path:
    path.write_text("".join(line + "\n" for line in lines))
    return path


def test_digest_ignores_pg_and_co(tmp_path: Path) -> None:
    """@PG carries MB_VERSION and argv, which differ by construction."""
    a = _sam(
        tmp_path / "a.sam",
        "@HD\tVN:1.6",
        "@PG\tID:minibwa\tVN:0.6-r416",
        "@CO\tanything",
        "r1\t0\tchrM\t1\t60\t5M",
    )
    b = _sam(
        tmp_path / "b.sam",
        "@HD\tVN:1.6",
        "@PG\tID:minibwa\tVN:0.6-nh13.1",
        "r1\t0\tchrM\t1\t60\t5M",
    )
    assert sam_digest(a) == sam_digest(b)


def test_digest_detects_an_alignment_change(tmp_path: Path) -> None:
    a = _sam(tmp_path / "a.sam", "@HD\tVN:1.6", "r1\t0\tchrM\t1\t60\t5M")
    b = _sam(tmp_path / "b.sam", "@HD\tVN:1.6", "r1\t0\tchrM\t1\t42\t5M")
    assert sam_digest(a) != sam_digest(b), "a MAPQ change must fail the gate"


def test_digest_detects_a_header_change(tmp_path: Path) -> None:
    """@SQ/@RG/@HD are real output; only @PG and @CO are exempt."""
    a = _sam(tmp_path / "a.sam", "@SQ\tSN:chrM\tLN:16569", "r1\t0\tchrM\t1\t60\t5M")
    b = _sam(tmp_path / "b.sam", "@SQ\tSN:chrM\tLN:16570", "r1\t0\tchrM\t1\t60\t5M")
    assert sam_digest(a) != sam_digest(b)


_stub_aligner = stub_aligner


def _stub_aligner_varying(path: Path, sam: str, flag: str, other: str) -> Path:
    """A `minibwa` stand-in whose output depends on whether `flag` was passed.

    Models the exact failure the extra `_MODES` entries exist to catch: a build
    that matches stock under default flags and diverges under one upstream flag,
    which a paired default-flags-only comparison passes.

    Emits the same flag line as `_stub_aligner` so the two agree in every mode
    except the one carrying `flag`.
    """
    path.write_text(
        '#!/bin/sh\nif [ "$1" = "index" ]; then exit 0; fi\n'
        f'case " $* " in *" {flag} "*) cat <<\'ALT\'\n{other}ALT\n'
        f";; *) cat <<'SAM'\n{sam}SAM\n;; esac\n"
        'flags=""; n=0\n'
        'for a in "$@"; do case "$a" in -*) flags="$flags $a" ;; *) n=$((n+1)) ;; esac; done\n'
        'printf \'mode\\t%s\\t%s\\n\' "$flags" "$n"\n'
    )
    path.chmod(0o755)
    return path


def _default_gate(results: list[GateResult]) -> GateResult:
    """The `default-flags-byte-identity` result, whichever order gates ran in."""
    [result] = [r for r in results if r.name == "default-flags-byte-identity"]
    return result


def _fixtures(tmp_path: Path) -> Path:
    directory = tmp_path / "fixtures"
    directory.mkdir()
    for name in ("chrM-human.fa.gz", "chrM-read_1.fa.gz", "chrM-read_2.fa.gz"):
        (directory / name).write_bytes(b"")
    return directory


def _identical_feature(name: str, output: str = "identical") -> Feature:
    return Feature(
        name=name,
        output=output,
        summary=name,
        upstream=Upstream(status="unsubmitted"),
    )


def test_the_gate_passes_identical_output_and_fails_a_difference(tmp_path: Path) -> None:
    """Hard-wiring `passed = True` used to leave the whole suite green: nothing
    drove `run_gates` far enough to compare two outputs at all.
    """
    fixtures = _fixtures(tmp_path)
    sam = "@HD\tVN:1.6\nr1\t0\tchrM\t1\t60\t5M\n"
    stock = _stub_aligner(tmp_path / "stock", sam)
    features = (_identical_feature("a"), _identical_feature("b", "conditional"))
    manifest = Manifest(features=features, withdrawn=())

    same = _stub_aligner(tmp_path / "same", sam)
    results = run_gates(same, stock, fixtures, manifest, tmp_path / "pass", tmp_path)
    assert all(r.passed for r in results), [r.detail for r in results if not r.passed]
    assert [r.name for r in results] == [
        "modes-are-distinct",
        "default-flags-byte-identity",
        "byte-identity:no-unmapped",
        "byte-identity:base-tag",
        "byte-identity:eqx-cigar",
        "byte-identity:single-end",
    ]
    assert _default_gate(results).detail == "2 feature(s) covered: a, b"

    differs = _stub_aligner(tmp_path / "differs", sam.replace("\t60\t", "\t42\t"))
    results = run_gates(differs, stock, fixtures, manifest, tmp_path / "fail", tmp_path)
    # Every byte-identity mode fails. `modes-are-distinct` still passes: it reads
    # stock alone, so a candidate regression neither triggers nor masks it.
    assert not any(r.passed for r in results if r.name != "modes-are-distinct")
    assert "SAM differs" in _default_gate(results).detail


def test_a_relative_binary_path_still_resolves(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """Both workflows pass `Path("./minibwa")`, which pathlib normalises to
    `minibwa` -- a slash-free string subprocess looks up on PATH, not in cwd.
    """
    fixtures = _fixtures(tmp_path)
    _stub_aligner(tmp_path / "minibwa", "@HD\tVN:1.6\n")
    monkeypatch.chdir(tmp_path)

    results = run_gates(
        Path("./minibwa"),
        Path("./minibwa"),
        fixtures,
        Manifest(features=(), withdrawn=()),
        tmp_path / "work",
        tmp_path,
    )
    assert all(r.passed for r in results), [r.detail for r in results if not r.passed]


def test_a_divergence_under_only_one_flag_fails_only_that_mode(tmp_path: Path) -> None:
    """The reason `_MODES` has more than one entry: a build can match stock under
    default flags and diverge under `--eqx` alone. The gate must catch it and name
    which invocation exposed it.
    """
    fixtures = _fixtures(tmp_path)
    sam = "@HD\tVN:1.6\nr1\t0\tchrM\t1\t60\t5M\n"
    stock = _stub_aligner(tmp_path / "stock", sam)
    candidate = _stub_aligner_varying(tmp_path / "cand", sam, "--eqx", sam.replace("5M", "3=1X1="))

    results = run_gates(
        candidate,
        stock,
        fixtures,
        Manifest(features=(_identical_feature("a"),), withdrawn=()),
        tmp_path / "work",
        tmp_path,
    )

    failed = [r for r in results if not r.passed]
    assert [r.name for r in failed] == ["byte-identity:eqx-cigar"]
    assert "--eqx" in failed[0].detail
    assert _default_gate(results).passed is True, "the old gate would have shipped this"


def test_a_redundant_mode_fails_the_distinctness_gate(tmp_path: Path) -> None:
    """`-a` was nearly added as a mode despite being a no-op in `map`. A mode that
    does not change stock's output inflates the coverage claim without adding
    evidence, so it must fail rather than quietly pass five times over.

    Uses a flag-INSENSITIVE stub -- every mode gets byte-identical output, which
    is exactly what a list of no-op flags would produce against a real aligner.
    """
    fixtures = _fixtures(tmp_path)
    flat = tmp_path / "flat"
    flat.write_text(
        '#!/bin/sh\nif [ "$1" = "index" ]; then exit 0; fi\necho "r1\t0\tchrM\t1\t60\t5M"\n'
    )
    flat.chmod(0o755)

    results = run_gates(
        flat, flat, fixtures, Manifest(features=(), withdrawn=()), tmp_path / "work", tmp_path
    )

    [distinct] = [r for r in results if r.name == "modes-are-distinct"]
    assert distinct.passed is False
    assert "redundant mode(s)" in distinct.detail
    # The byte-identity gates still pass -- the binary matches itself. Only the
    # claim that five modes were exercised is false, which is the point.
    assert all(r.passed for r in results if r.name != "modes-are-distinct")


def test_changes_output_features_always_fail(tmp_path: Path) -> None:
    """Design section 8: a changes-output feature is blocked until measured."""
    manifest = Manifest(
        features=(
            Feature(
                name="risky",
                output="changes-output",
                summary="x",
                upstream=Upstream(status="unsubmitted"),
            ),
        ),
        withdrawn=(),
    )
    results = run_gates(
        Path("/nonexistent"), Path("/nonexistent"), tmp_path, manifest, tmp_path, tmp_path
    )
    blocked = [r for r in results if r.name == "changes-output:risky"]
    assert blocked and blocked[0].passed is False


def test_binary_failure_is_a_gate_failure_not_a_traceback(tmp_path: Path) -> None:
    """A crashing aligner must report FAIL, not blow up the workflow."""
    results = run_gates(
        Path("/nonexistent"),
        Path("/nonexistent"),
        tmp_path,
        Manifest(features=(), withdrawn=()),
        tmp_path,
        tmp_path,
    )
    assert any(not r.passed and "could not run" in r.detail for r in results)


@pytest.mark.parametrize("command", ["index", "map"])
@pytest.mark.parametrize("ending", ["exit 1", "exec sleep 30"])
def test_an_aligner_that_fails_or_hangs_after_correct_output_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, command: str, ending: str
) -> None:
    monkeypatch.setattr(gates, "_ALIGN_TIMEOUT_S", 1)
    sam = "@HD\tVN:1.6\nr1\t0\tchrM\t1\t60\t5M\n"
    stock = stub_aligner(tmp_path / "stock", sam)
    bad = tmp_path / "bad"
    bad.write_text(f'#!/bin/sh\n"{stock}" "$@"\nif [ "$1" = {command} ]; then {ending}; fi\n')
    bad.chmod(0o755)
    empty = Manifest(features=(), withdrawn=())
    [result] = run_gates(bad, stock, _fixtures(tmp_path), empty, tmp_path / "w", tmp_path)
    assert not result.passed and "could not run the aligner" in result.detail


# --- feature test suites: the positive-path coverage byte-identity cannot give ---


STOCK = Path("stock")


def _suite(directory: Path, name: str, *, exit_code: int, message: str = "") -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / name
    path.write_text(f"#!/bin/sh\necho '{message}'\nexit {exit_code}\n")
    path.chmod(0o755)
    return path


def _with_tests(name: str, *tests: str) -> Feature:
    return Feature(
        name=name,
        output="identical",
        summary=name,
        upstream=Upstream(status="unsubmitted"),
        tests=tests,
    )


def test_a_features_suites_run_and_pass(tmp_path: Path) -> None:
    _suite(tmp_path / "test/x", "test-a.sh", exit_code=0)
    _suite(tmp_path / "test/x", "test-b.sh", exit_code=0)
    manifest = Manifest(features=(_with_tests("x", "test/x/test-*.sh"),), withdrawn=())

    results = run_feature_suites(tmp_path, STOCK, manifest)

    assert [r.name for r in results] == ["tests:x"]
    assert results[0].passed
    assert "2" in results[0].detail


def test_a_failing_suite_fails_the_gate_and_is_named(tmp_path: Path) -> None:
    _suite(tmp_path / "test/x", "test-ok.sh", exit_code=0)
    _suite(tmp_path / "test/x", "test-bad.sh", exit_code=1, message="boom")
    manifest = Manifest(features=(_with_tests("x", "test/x/test-*.sh"),), withdrawn=())

    results = run_feature_suites(tmp_path, STOCK, manifest)

    assert not results[0].passed
    assert "test-bad.sh" in results[0].detail
    assert "test-ok.sh" not in results[0].detail, "only the failures are worth naming"
    assert "boom" in results[0].detail, "the failure's output is what makes CI diagnosable"


def test_a_feature_without_a_suite_directory_produces_no_gate(tmp_path: Path) -> None:
    manifest = Manifest(features=(_with_tests("x"),), withdrawn=())

    assert run_feature_suites(tmp_path, STOCK, manifest) == []


def test_a_pattern_that_matches_nothing_fails(tmp_path: Path) -> None:
    """Even beside one that does: a renamed suite must not quietly stop running."""
    _suite(tmp_path / "test/x", "test-a.sh", exit_code=0)
    feature = _with_tests("x", "test/x/test-*.sh", "test/gone.sh")

    [result] = run_feature_suites(tmp_path, STOCK, Manifest(features=(feature,), withdrawn=()))

    assert not result.passed
    assert result.detail == "nothing matches test/gone.sh"


def test_overlapping_patterns_run_a_suite_once(tmp_path: Path) -> None:
    _suite(tmp_path / "test/x", "test-a.sh", exit_code=0)
    feature = _with_tests("x", "test/x/test-*.sh", "test/x/test-a.sh")
    [result] = run_feature_suites(tmp_path, STOCK, Manifest(features=(feature,), withdrawn=()))
    assert result.detail == "1 suite(s) passed"


def test_suites_run_from_the_repo_with_no_arguments(tmp_path: Path) -> None:
    """They find the binary as `./minibwa`."""
    _suite(tmp_path / "test/x", "test-cwd.sh", exit_code=0)
    (tmp_path / "test/x/test-cwd.sh").write_text('test -d test/x && test "$#" = 0\n')
    manifest = Manifest(features=(_with_tests("x", "test/x/*.sh"),), withdrawn=())
    assert run_feature_suites(tmp_path, STOCK, manifest)[0].passed


def test_suites_are_told_where_the_stock_binary_is(tmp_path: Path) -> None:
    """Without it they skip their comparisons with stock, and still pass."""
    _suite(tmp_path / "test/x", "test-env.sh", exit_code=0)
    (tmp_path / "test/x/test-env.sh").write_text('echo "$MB_STOCK $BASELINE"; exit 1\n')
    manifest = Manifest(features=(_with_tests("x", "test/x/*.sh"),), withdrawn=())
    stock = tmp_path / "stock"
    [result] = run_feature_suites(tmp_path, stock, manifest)
    assert f"{stock.resolve()} {stock.resolve()}" in result.detail


@pytest.mark.parametrize("limit", ["_SUITE_TIMEOUT_S", "_ALL_SUITES_TIMEOUT_S"])
def test_a_hung_suite_fails_and_is_named(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, limit: str
) -> None:
    monkeypatch.setattr(gates, limit, 0.2)
    _suite(tmp_path / "test/x", "test-hung.sh", exit_code=0)
    (tmp_path / "test/x/test-hung.sh").write_text("sleep 20\n:\n")
    manifest = Manifest(features=(_with_tests("x", "test/x/*.sh"),), withdrawn=())
    start = time.monotonic()
    [result] = run_feature_suites(tmp_path, STOCK, manifest)
    assert time.monotonic() - start < 10, "the program it started must not hold things up"
    assert not result.passed and "test-hung.sh: timed out" in result.detail


def test_suite_output_that_is_not_utf8_is_still_reported(tmp_path: Path) -> None:
    _suite(tmp_path / "test/x", "test-bytes.sh", exit_code=0)
    (tmp_path / "test/x/test-bytes.sh").write_text("printf 'caf\\351'; exit 1\n")
    manifest = Manifest(features=(_with_tests("x", "test/x/*.sh"),), withdrawn=())
    [result] = run_feature_suites(tmp_path, STOCK, manifest)
    assert "test-bytes.sh: caf" in result.detail


def test_run_gates_includes_the_feature_suites(tmp_path: Path) -> None:
    """Wired into run_gates, not left as a function nothing calls."""
    _suite(tmp_path / "test/x", "test-a.sh", exit_code=0)
    manifest = Manifest(features=(_with_tests("x", "test/x/test-*.sh"),), withdrawn=())
    stock = stub_aligner(tmp_path / "stock", "@SQ\tSN:chrM\nr1\t0\tchrM\t1\t60\t10M\n")
    cand = stub_aligner(tmp_path / "cand", "@SQ\tSN:chrM\nr1\t0\tchrM\t1\t60\t10M\n")
    fixtures = tmp_path / "fx"
    fixtures.mkdir()
    for f in ("chrM-human.fa.gz", "chrM-read_1.fa.gz", "chrM-read_2.fa.gz"):
        (fixtures / f).write_bytes(b"")

    results = run_gates(cand, stock, fixtures, manifest, tmp_path / "wd", tmp_path)

    assert any(r.name == "tests:x" for r in results)
