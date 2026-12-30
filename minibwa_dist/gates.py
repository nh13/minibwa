"""Output gates: prove the distribution still aligns exactly like upstream.

Every `identical` feature must leave the SAM byte-for-byte unchanged, and every
`conditional` feature must do so in its negative case (the condition unmet).
This is what makes a rebase safe to publish: git moves text, not meaning, and only a
real alignment comparison can catch a patch that still applies but is now wrong.
"""

from __future__ import annotations

import hashlib
import os
import subprocess
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

from minibwa_dist.manifest import Manifest

# @PG carries MB_VERSION and the command line, and @CO is free-form; both differ
# between a stock and a downstream build by construction. Every other header
# line -- @HD, @SQ, @RG -- is real output and a change in it is a regression.
_EXEMPT_HEADERS = (b"@PG", b"@CO")

# One entry per gated invocation: a label, the flags added after `map`, and
# whether the second read file is passed. `default-flags` comes first and is the
# invocation `default-flags-byte-identity` is named for -- it is also the only one
# whose detail carries the feature coverage list, so the other three do not repeat
# a fourteen-name list in the CI log.
#
# The extra four exist because one default paired run leaves most of `format.c`
# unexercised, and `format.c` is the file downstream churns hardest. `-u`
# reaches unmapped-record suppression, `-b MD` reaches tag emission, `--eqx`
# reaches CIGAR construction, and the single-end run reaches the unpaired paths a
# paired-only comparison never enters. All are upstream flags with no downstream
# feature enabled, so the `identical` contract binds on every one of them.
#
# Every entry is verified to CHANGE the output on upstream's chrM fixture -- a
# mode whose SAM matches the default one is a second copy of the default gate
# wearing a different name. Two candidates were rejected on exactly that test:
# `-a`, which in `map` is only `flag &= ~MB_F_PAF` and so is a no-op because SAM
# is already the default (it means all-hits in the OTHER subcommand, which is
# where the habit comes from), and `--outn`/`--outs`/`-N`, because this fixture
# produces no secondary alignments for them to emit. Secondary-record emission is
# therefore NOT covered here, and cannot be without a new fixture.
_MODES: tuple[tuple[str, tuple[str, ...], bool], ...] = (
    ("default-flags", (), True),
    ("no-unmapped", ("-u",), True),
    ("base-tag", ("-b", "MD"), True),
    ("eqx-cigar", ("--eqx",), True),
    ("single-end", (), False),
)


# Limits on anything that can hang. All of it has to fit inside the job's own limit in
# distro-gate.yml: when the runner kills the job, no result is printed at all. Suites
# normally finish in seconds.
_ALIGN_TIMEOUT_S = 120
_SUITE_TIMEOUT_S = 120
_ALL_SUITES_TIMEOUT_S = 40 * 60

# Enough failures to see the pattern, not so many that one gate line is a log
# dump: 15 failing suites at 800 characters each is a 12KB single line.
_MAX_REPORTED_FAILURES = 3


def _tail(text: str, limit: int = 800) -> str:
    """The last `limit` characters, which is where a shell suite says why it failed."""
    text = text.strip()
    return text if len(text) <= limit else "..." + text[-limit:]


def _gate_name(label: str) -> str:
    """Gate name for a mode label.

    `default-flags-byte-identity` is load-bearing text: the runbook and the
    release notes name it, so it keeps its spelling rather than becoming
    `byte-identity:default-flags` for symmetry.
    """
    return "default-flags-byte-identity" if label == "default-flags" else f"byte-identity:{label}"


@dataclass(frozen=True)
class GateResult:
    """Outcome of one gate."""

    name: str
    passed: bool
    detail: str


def sam_digest(path: Path) -> str:
    """sha256 over a SAM file, excluding only the @PG and @CO header lines."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for line in handle:
            if not line.startswith(_EXEMPT_HEADERS):
                digest.update(line)
    return digest.hexdigest()


def align_fixture(binary: Path, fixture_dir: Path, workdir: Path) -> dict[str, Path]:
    """Index the chrM fixture with `binary` and align it once per `_MODES` entry.

    Returns the SAM path for each mode label. One index serves every mode: the
    index is a function of the reference and the binary, not of the mapping flags.

    `minibwa map` takes an index, not a FASTA, so the index is built here -- with
    the SAME binary under test, never shared between stock and candidate, so an
    index-format regression from `index-threads-v2` cannot hide behind a stock index.

    Uses upstream's own `test/chrM-*.fa.gz`; no fixture data is added to the repo.
    """
    # `Path("./minibwa")` normalises to `"minibwa"` (pathlib drops the leading
    # `./`), and subprocess then treats a slash-free string as a PATH lookup
    # rather than a path relative to cwd -- silently missing a same-directory
    # binary. Resolve to an absolute path so a relative `binary` still works.
    binary = binary.resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    prefix = workdir / "chrM"
    subprocess.run(
        [str(binary), "index", str(fixture_dir / "chrM-human.fa.gz"), str(prefix)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=True,
        timeout=_ALIGN_TIMEOUT_S,
    )
    reads = [str(fixture_dir / "chrM-read_1.fa.gz"), str(fixture_dir / "chrM-read_2.fa.gz")]
    sams: dict[str, Path] = {}
    for label, flags, paired in _MODES:
        out = workdir / f"aln.{label}.sam"
        with out.open("w") as handle:
            subprocess.run(
                [str(binary), "map", *flags, str(prefix), *(reads if paired else reads[:1])],
                stdout=handle,
                stderr=subprocess.DEVNULL,
                check=True,
                timeout=_ALIGN_TIMEOUT_S,
            )
        sams[label] = out
    return sams


def _modes_are_distinct(stock_digests: dict[str, str]) -> GateResult:
    """Assert every `_MODES` entry actually changes stock's output.

    A mode whose SAM equals another mode's is not a second gate, it is the same
    gate reported twice -- the coverage claim inflates while the evidence does
    not. This fires on the STOCK digests, so it is a property of the mode list and
    upstream's fixture alone; a candidate regression cannot mask it, and cannot
    trigger it either.

    It exists because `-a` was very nearly added as a mode: in `map` it is only
    `flag &= ~MB_F_PAF`, a no-op given SAM is the default, and it was caught by
    running the comparison by hand rather than by anything in this file. The same
    check now runs on every sync, on both architectures.
    """
    by_digest: dict[str, list[str]] = {}
    for label, digest in stock_digests.items():
        by_digest.setdefault(digest, []).append(label)
    duplicates = [labels for labels in by_digest.values() if len(labels) > 1]
    if duplicates:
        groups = "; ".join(" == ".join(labels) for labels in duplicates)
        return GateResult(
            name="modes-are-distinct",
            passed=False,
            detail=f"redundant mode(s) -- identical stock output: {groups}",
        )
    return GateResult(
        name="modes-are-distinct",
        passed=True,
        detail=f"{len(stock_digests)} mode(s), each with distinct stock output",
    )


def run_feature_suites(repo: Path, stock_bin: Path, manifest: Manifest) -> list[GateResult]:
    """Run the suites of every feature that declares `tests`.

    Byte-identity proves a feature leaves stock behaviour alone, but says nothing
    about the paths it turns on, because those change output on purpose. The
    feature's own suites are the only check of them.

    Suites run from `repo` with no arguments, as `make test` runs them. Two variables name
    the stock binary, because suites skip their comparisons with stock without one.
    """
    stock = str(stock_bin.resolve())
    env = {**os.environ, "MB_STOCK": stock, "BASELINE": stock}
    deadline = time.monotonic() + _ALL_SUITES_TIMEOUT_S
    results: list[GateResult] = []
    for feature in manifest.features:
        if not feature.tests:
            continue
        name = f"tests:{feature.name}"
        found = {pattern: sorted(repo.glob(pattern)) for pattern in feature.tests}
        if absent := [pattern for pattern, paths in found.items() if not paths]:
            # Skipping these would report coverage that does not exist.
            detail = f"nothing matches {', '.join(absent)}"
            results.append(GateResult(name=name, passed=False, detail=detail))
            continue
        scripts = sorted({path for paths in found.values() for path in paths})
        failures: list[str] = []
        for script in scripts:
            limit = min(_SUITE_TIMEOUT_S, max(0, deadline - time.monotonic()))
            # A file, not a pipe: a hung program that the suite started would hold a pipe
            # open after the timeout kills the shell, and reading it would never end.
            with tempfile.TemporaryFile() as log:
                try:
                    proc = subprocess.run(
                        ["sh", str(script)],
                        cwd=repo,
                        env=env,
                        stdout=log,
                        stderr=subprocess.STDOUT,
                        timeout=limit,
                    )
                    log.seek(0)
                    ok, output = proc.returncode == 0, log.read().decode(errors="replace")
                except subprocess.TimeoutExpired:
                    ok, output = False, f"timed out after {limit:.0f}s"
            if not ok:
                failures.append(f"{script.name}: {_tail(output)}")
        results.append(
            GateResult(
                name=name,
                passed=not failures,
                detail=(
                    f"{len(scripts)} suite(s) passed"
                    if not failures
                    else f"{len(failures)} of {len(scripts)} failed -- "
                    + " | ".join(failures[:_MAX_REPORTED_FAILURES])
                    + (
                        f" (+{len(failures) - _MAX_REPORTED_FAILURES} more)"
                        if len(failures) > _MAX_REPORTED_FAILURES
                        else ""
                    )
                ),
            )
        )
    return results


def run_gates(
    candidate_bin: Path,
    stock_bin: Path,
    fixture_dir: Path,
    manifest: Manifest,
    workdir: Path,
    repo: Path,
) -> list[GateResult]:
    """Run every gate implied by the manifest.

    The comparisons cover all `identical` features and the NEGATIVE case of every
    `conditional` feature at once: with no feature flag set and a reference
    carrying no ALT contigs, none of them may alter a single record -- under any
    of the upstream invocations in `_MODES`, not merely the default one.

    The POSITIVE case of a conditional feature (`--meth`, `-L`, an ALT index) changes
    output on purpose, so only that feature's own suites, run from `repo`, cover it.
    """
    results: list[GateResult] = []
    try:
        stock_sams = align_fixture(stock_bin, fixture_dir, workdir / "stock")
        cand_sams = align_fixture(candidate_bin, fixture_dir, workdir / "cand")
    except (subprocess.SubprocessError, OSError) as exc:
        results.append(
            GateResult(
                name="default-flags-byte-identity",
                passed=False,
                detail=f"could not run the aligner: {exc}",
            )
        )
    else:
        covered = [f.name for f in manifest.features if f.output in ("identical", "conditional")]
        coverage = f"{len(covered)} feature(s) covered: {', '.join(covered)}"
        stock_digests = {label: sam_digest(stock_sams[label]) for label, _, _ in _MODES}
        results.append(_modes_are_distinct(stock_digests))
        for label, flags, paired in _MODES:
            stock = stock_digests[label]
            cand = sam_digest(cand_sams[label])
            passed = stock == cand
            invocation = " ".join(("map", *flags)) + (" (paired)" if paired else " (single-end)")
            results.append(
                GateResult(
                    name=_gate_name(label),
                    passed=passed,
                    # Only the default-flags gate reports coverage; repeating a
                    # fourteen-name list four times buries the one line that
                    # differs when a mode fails.
                    detail=(
                        (coverage if label == "default-flags" else invocation)
                        if passed
                        else f"SAM differs under `{invocation}`: "
                        f"stock {stock[:12]} vs candidate {cand[:12]}"
                    ),
                )
            )

    results.extend(run_feature_suites(repo, stock_bin, manifest))

    for feature in manifest.features:
        if feature.output == "changes-output":
            results.append(
                GateResult(
                    name=f"changes-output:{feature.name}",
                    passed=False,
                    detail="requires a real-data concordance measurement before release",
                )
            )
    return results
