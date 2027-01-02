"""Contract tests for the shell the workflows run.

The engine is tested directly. Here each test takes one step's exact `run:` text and
runs it the way Actions does, `bash -e -o pipefail`, with stubs for `git`, `gh`,
`python` and `make`. Checking exit codes and the commands the stubs saw catches a guard
that still reads correctly but no longer guards.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

import pytest

from minibwa_dist.gates import _ALL_SUITES_TIMEOUT_S
from minibwa_dist.tests import yaml_lite

ROOT = Path(__file__).resolve().parents[2]
WORKFLOWS = ROOT / ".github" / "workflows"


def _parsed(name: str) -> dict[str, object]:
    return yaml_lite.parse((WORKFLOWS / f"distro-{name}.yml").read_text())


def _release() -> dict[str, object]:
    return _parsed("release")


def _run(workflow: dict[str, object], job: str, name: str) -> str:
    """The exact `run:` script text of the step named `name` in `job`."""
    value = yaml_lite.step(workflow, job, name=name).get("run")
    assert isinstance(value, str), f"step {name!r} in job {job!r} has no run: script"
    return value


def _condition(workflow: str, job: str, step: str | None = None) -> str | None:
    """The `if:` of a job or of one of its steps, on one line."""
    parsed = _parsed(workflow)
    where = yaml_lite.step(parsed, job, name=step) if step else parsed["jobs"][job]
    return None if where.get("if") is None else " ".join(where["if"].split())


def _mktemp_path() -> Path:
    """A fresh, empty file path a stub can log to, closed but not deleted.

    `tempfile.mkstemp` returns an open file descriptor as well as the path;
    the descriptor is only needed to guarantee the name is unique and unused,
    so it is closed immediately -- the stub subprocess writes to the path via
    a fresh `>>` open, not through this handle.
    """
    fd, path = tempfile.mkstemp()
    os.close(fd)
    return Path(path)


def _executable(text: str) -> str:
    """`text` with shell comment lines dropped, for "this command is gone"
    assertions against a step's own `run:` body.

    A `#`-led line here is a genuine shell comment (the YAML layer already
    stripped anything that was a YAML comment when `yaml_lite` parsed the
    block scalar) -- so this is "what bash actually executes", not "what
    appears in the script's text". That distinction is what defeats a
    mutation that reintroduces a removed command as a comment sitting next to
    an innocuous replacement.
    """
    return "\n".join(line for line in text.splitlines() if not line.lstrip().startswith("#"))


def _sh(
    script: str,
    *,
    stubs: dict[str, str],
    cwd_executables: dict[str, str] | None = None,
    cwd_files: dict[str, str] | None = None,
    extra_env: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    """Run `script` -- one step's exact `run:` text -- the way Actions' own
    `shell: bash` executes it, with `stubs` (command name -> script body)
    standing in for external tools on `PATH`.

    `cwd_executables` covers `./minibwa`-style calls, which resolve relative
    to the working directory and are never found via `PATH`. `PATH` is the
    inherited one with the stub directory prepended, not a hardcoded list --
    this suite runs on both a developer's machine and `ubuntu-latest`, and a
    hardcoded path list would quietly stop finding `bash`/`git` on one of them.
    """
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        bin_dir = work / "bin"
        bin_dir.mkdir()
        for command, body in stubs.items():
            stub = bin_dir / command
            stub.write_text(f"#!/bin/bash\n{body}\n")
            stub.chmod(0o755)
        for name, body in (cwd_executables or {}).items():
            exe = work / name
            exe.write_text(f"#!/bin/bash\n{body}\n")
            exe.chmod(0o755)
        for name, content in (cwd_files or {}).items():
            (work / name).write_text(content)
        env = {
            **os.environ,
            "PATH": f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}",
            **(extra_env or {}),
        }
        return subprocess.run(
            ["bash", "-e", "-o", "pipefail", "-c", script],
            cwd=work,
            env=env,
            capture_output=True,
            text=True,
        )


# A stub that appends its name and arguments to $CALLS, then runs `body`.
def _logged(name: str, body: str = "") -> str:
    return f'echo "{name} $*" >> "$CALLS"\n{body}'


def _trace(
    workflow: str,
    job: str,
    step: str,
    *,
    env: dict[str, str],
    files: dict[str, str] | None = None,
    **stubs: str,
) -> tuple[subprocess.CompletedProcess[str], list[str], str]:
    """Run a step with logging stubs. Returns the result, the calls and $GITHUB_OUTPUT."""
    calls, output = _mktemp_path(), _mktemp_path()
    commands = {name: _logged(name, stubs.get(name, "")) for name in ("git", "gh", "python")}
    # The real paths are absolute, so point them at a directory of this run's own.
    script = _run(_parsed(workflow), job, step).replace("/tmp/", "./")
    logs = {"GITHUB_OUTPUT": str(output), "GITHUB_STEP_SUMMARY": os.devnull, "CALLS": str(calls)}
    result = _sh(script, stubs=commands, cwd_files=files, extra_env={**logs, **env})
    seen, written = calls.read_text().splitlines(), output.read_text()
    calls.unlink()
    output.unlink()
    return result, seen, written


def _build(json_out: str, rc: int, **env: str) -> tuple[int, list[str], str]:
    result, calls, output = _trace(
        "sync",
        "candidate",
        "Build the candidate",
        env={"PROPOSED": "", "DROP": "", **env},
        python=f"echo '{json_out}'; exit {rc}",
    )
    return result.returncode, calls, output


def test_sync_passes_the_candidate_to_the_gates() -> None:
    rc, calls, output = _build('{"status": "ready", "head": "abc", "version": "1"}', 0)
    assert rc == 0
    assert output.splitlines() == ["status=ready", "head=abc", "version=1"]
    [call] = [c for c in calls if c.startswith("python")]
    assert "--current origin/feature-stack" in call and "--dist origin/dist" in call
    assert "--proposed" not in call and "--drop" not in call


def test_sync_passes_on_its_dispatch_inputs() -> None:
    _, calls, _ = _build('{"status": "ready"}', 0, PROPOSED="my-fix", DROP="one")
    [call] = [c for c in calls if c.startswith("python")]
    assert "--proposed origin/my-fix" in call and "--drop one" in call


def test_sync_clears_old_candidates_but_not_one_awaiting_ship() -> None:
    old, waiting = "a" * 40, "b" * 40
    refs = "".join(f"{sha}\\trefs/heads/candidate/{sha}\\n" for sha in (old, waiting))
    result, calls, _ = _trace(
        "sync",
        "candidate",
        "Push the candidate for the gates to build",
        env={"HEAD": "c"},
        git=f"if [ \"$1\" = ls-remote ]; then printf '{refs}'; fi",
        gh=f"echo '<!-- candidate: {waiting} -->'",
    )
    assert result.returncode == 0
    assert [c for c in calls if c.startswith("git push")] == [
        f"git push origin --delete refs/heads/candidate/{old}",
        "git push origin c:refs/heads/candidate/c",
    ]


def test_sync_fails_on_a_conflict_but_still_says_what_it_was() -> None:
    rc, _, output = _build('{"status": "conflict", "feature": "one"}', 3)
    assert rc == 3
    assert "status=conflict" in output and "head=\n" in output


def test_sync_fails_on_any_other_error() -> None:
    rc, _, output = _build("", 1)
    assert (rc, output) == (1, "")


def test_sync_updates_only_the_mirror_of_upstream() -> None:
    step = "Fetch upstream and update the fork's mirror of it"
    env = {"UPSTREAM_URL": "url", "UPSTREAM_BRANCH": "master"}
    _, calls, _ = _trace("sync", "candidate", step, env=env)
    assert [c for c in calls if "push" in c] == [
        "git push origin refs/remotes/upstream/master:refs/heads/master"
    ]


def test_sync_closes_old_failures_once_dist_is_up_to_date() -> None:
    step = "Close failure issues when dist is already up to date"
    assert _condition("sync", "candidate", step) == "steps.build.outputs.status == 'unchanged'"
    _, calls, _ = _trace("sync", "candidate", step, env={}, gh='[ "$2" = close ] || echo 5')
    assert any(c.startswith("gh issue close 5") for c in calls)


def test_a_conflict_files_an_issue_naming_the_feature_and_files() -> None:
    step = "File an issue about a conflict"
    assert _condition("sync", "candidate", step) == (
        "failure() && steps.build.outputs.status == 'conflict'"
    )
    conflict = {"status": "conflict", "feature": "one", "commit": "a" * 40, "files": ["x.c"]}
    result, calls, _ = _trace(
        "sync",
        "candidate",
        step,
        env={},
        files={"candidate.json": json.dumps(conflict)},
        gh='[ "$1 $2" != "issue create" ] || cat body.md',
    )
    assert any("issue create --title sync: one no longer applies to upstream" in c for c in calls)
    assert "`one` (aaaaaaa) conflicts with upstream in: `x.c`" in result.stdout


def test_sync_publishes_only_what_passed_and_needs_no_review() -> None:
    jobs = _parsed("sync")["jobs"]
    assert jobs["gate"]["uses"] == "./.github/workflows/distro-gate.yml"
    assert jobs["gate"]["with"]["ref"] == "${{ needs.candidate.outputs.head }}"
    assert jobs["publish"]["needs"] == "[candidate, gate]"
    # With no condition, a job runs only if everything it needs succeeded.
    assert _condition("sync", "publish") is None
    status = "needs.candidate.outputs.status == "
    assert _condition("sync", "publish", "Publish") == status + "'ready'"
    assert _condition("sync", "publish", REVIEW) == status + "'review'"


def test_the_gate_cannot_be_skipped_or_ignored() -> None:
    jobs = _parsed("gate")["jobs"]
    present = "steps.backend.outputs.present == 'true'"
    allowed = {None, present, f"{present} && steps.cache.outputs.cache-hit != 'true'"}
    for name, job in jobs.items():
        assert "if" not in job and "continue-on-error" not in job
        for step in job["steps"]:
            assert "continue-on-error" not in step
            assert step.get("if") in (allowed if name == "cp-occ" else {None}), step


def test_the_gate_compares_with_the_upstream_commit_the_stack_sits_on() -> None:
    env = {"UPSTREAM_URL": "url", "UPSTREAM_BRANCH": "master"}
    script = _run(
        _parsed("gate"), "identity", "Build this commit and the upstream commit it sits on"
    )
    result = _sh(
        script,
        stubs={
            "git": 'if [ "$1" = merge-base ]; then echo base; else echo "git $*"; fi',
            "make": "",
            "nproc": "echo 1",
        },
        extra_env=env,
    )
    assert "git worktree add --detach /tmp/stock base" in result.stdout


@pytest.mark.parametrize("present", [True, False])
def test_the_cp_occ_tests_run_only_if_the_feature_is_on_the_stack(present: bool) -> None:
    script = _run(_parsed("gate"), "cp-occ", "See whether this stack has the backend")
    setup = "mkdir -p minibwa_dist/features; "
    setup += "touch minibwa_dist/features/cp-occ-backend.toml; " if present else ""
    result = _sh(f"{setup}GITHUB_OUTPUT=out; {script}\ncat out 2>/dev/null || true", stubs={})
    assert result.returncode == 0
    assert ("present=true" in result.stdout) == present


ZLIBNG_STEP = "Build with zlib-ng and test it"


ZLIBNG_TOML = "minibwa_dist/features/zlib-ng.toml"
ZLIBNG_CACHED = "zlib-ng/lib/libz.a"
ZLIBNG_SUITE = "test/zlib-ng/test-zlib-ng.sh"
ZLIBNG_TESTED = [
    "make -j1 ZLIBNG=./zlib-ng",
    f"ZLIBNG=./zlib-ng MB_STOCK=./stock/minibwa sh {ZLIBNG_SUITE}",
]
MAP_EXIT_TOML = "minibwa_dist/features/map-exit-code.toml"
MAP_EXIT_SUITES = ["test/map-exit/test-exit.sh", "test/map-exit/test-other.sh"]


def _zlib_ng(*files: str, failing: str = "") -> tuple[int, list[str]]:
    """Run the zlib-ng step in a checkout (and cache) that holds `files`.

    Returns its exit code and what it ran. The suite `failing` fails, as does one that
    is not there.
    """
    gate = _parsed("gate")
    setup = "unset ZLIBNG MB_STOCK\n"
    setup += "".join(f"mkdir -p $(dirname {f}); touch {f}\n" for f in files)
    script = _run(gate, "identity", ZLIBNG_STEP).replace("/tmp/", "./")
    configure = "zlib-ng-src/configure"
    git = f"""if [ "$1" = init ]; then mkdir -p zlib-ng-src
        printf '#!/bin/bash\necho configure $*' > {configure}; chmod +x {configure}; fi"""
    sh = f"""echo "${{ZLIBNG:+ZLIBNG=$ZLIBNG }}${{MB_STOCK:+MB_STOCK=$MB_STOCK }}sh $*"
        [ -f "$1" ] && [ "$1" != "{failing}" ]"""
    stubs = {"git": f'echo "git $*"\n{git}', "nproc": "echo 1", "make": 'echo "make $*"', "sh": sh}
    env = {name: gate["env"][name] for name in ("ZLIBNG_SHA", "ZLIBNG_FLAGS")}
    result = _sh(setup + script, stubs=stubs, extra_env=env)
    return result.returncode, result.stdout.splitlines()


def test_the_zlib_ng_step_does_nothing_if_the_feature_is_not_on_the_stack() -> None:
    """Otherwise a stack without it could never pass the gate that is already on `dist`."""
    rc, [notice] = _zlib_ng(MAP_EXIT_TOML, *MAP_EXIT_SUITES)
    assert rc == 0 and notice.startswith("::notice::")


def test_the_zlib_ng_step_builds_the_library_only_if_it_is_not_cached() -> None:
    files = [ZLIBNG_TOML, ZLIBNG_SUITE, MAP_EXIT_SUITES[0]]
    tested = [*ZLIBNG_TESTED, f"sh {MAP_EXIT_SUITES[0]}"]
    sha = _parsed("gate")["env"]["ZLIBNG_SHA"]
    url = "https://github.com/zlib-ng/zlib-ng.git"
    assert _zlib_ng(*files) == (
        0,
        [
            "git init -q ./zlib-ng-src",
            f"git -C ./zlib-ng-src fetch -q --depth 1 {url} {sha}",
            "git -C ./zlib-ng-src checkout -q FETCH_HEAD",
            "configure --static --zlib-compat --prefix=./zlib-ng",
            "make -j1",
            "make install",
            *tested,
        ],
    )
    assert _zlib_ng(*files, ZLIBNG_CACHED) == (0, tested)


@pytest.mark.parametrize("has_feature", [True, False])
def test_the_zlib_ng_step_also_runs_every_map_exit_suite(has_feature: bool) -> None:
    files = [ZLIBNG_TOML, ZLIBNG_CACHED, ZLIBNG_SUITE, *MAP_EXIT_SUITES]
    files += [MAP_EXIT_TOML] if has_feature else []
    assert _zlib_ng(*files) == (0, [*ZLIBNG_TESTED, *(f"sh {s}" for s in MAP_EXIT_SUITES)])


def test_the_zlib_ng_step_needs_a_map_exit_suite_only_if_the_feature_is_on_the_stack() -> None:
    files = [ZLIBNG_TOML, ZLIBNG_CACHED, ZLIBNG_SUITE]
    rc, [*calls, notice] = _zlib_ng(*files)
    assert (rc, calls) == (0, ZLIBNG_TESTED) and notice.startswith("::notice::")
    rc, _ = _zlib_ng(*files, MAP_EXIT_TOML)
    assert rc != 0


@pytest.mark.parametrize("failing", [ZLIBNG_SUITE, *MAP_EXIT_SUITES])
def test_the_zlib_ng_step_fails_if_a_suite_does(failing: str) -> None:
    files = [ZLIBNG_TOML, ZLIBNG_CACHED, ZLIBNG_SUITE, *MAP_EXIT_SUITES]
    rc, calls = _zlib_ng(*files, failing=failing)
    assert rc != 0 and calls[-1].endswith(f"sh {failing}")


def test_the_cached_zlib_ng_is_replaced_when_its_version_or_flags_change() -> None:
    steps = _parsed("gate")["jobs"]["identity"]["steps"]
    [cache] = [s["with"] for s in steps if s.get("uses", "").startswith("actions/cache@")]
    # No `restore-keys`, which would restore another version. GitHub also takes an entry whose
    # key merely starts with this one, so the part that always has the same length is last.
    parts = ("matrix.os", "env.ZLIBNG_FLAGS", "env.ZLIBNG_SHA")
    key = "-".join(["zlib-ng", *(f"${{{{ {part} }}}}" for part in parts)])
    assert cache == {"path": "/tmp/zlib-ng", "key": key}


def test_a_run_that_fails_or_times_out_files_an_issue() -> None:
    # GitHub reports a job that hit its time limit as cancelled.
    assert _condition("sync", "report-failure") == (
        "!cancelled() && (contains(needs.*.result, 'failure') || "
        "contains(needs.*.result, 'cancelled')) && needs.candidate.outputs.status != 'conflict'"
    )


@pytest.mark.parametrize(
    ("status", "expected", "restarts"), [(0, 0, False), (4, 0, True), (1, 1, False)]
)
def test_publish_starts_another_run_only_when_a_branch_moved(
    status: int, expected: int, restarts: bool
) -> None:
    result, calls, _ = _trace(
        "sync",
        "publish",
        "Publish",
        env={"HEAD": "abc", "VERSION": "1", "PROPOSED": "", "DROP": "one"},
        python=f"exit {status}",
    )
    assert result.returncode == expected
    assert ("gh workflow run distro-sync.yml -f proposed= -f drop=one" in calls) == restarts
    assert "git push origin --delete candidate/abc" in calls


def test_publish_can_be_rerun_and_closes_what_it_settled() -> None:
    result, calls, _ = _trace(
        "sync",
        "publish",
        "Publish",
        env={"HEAD": "abc", "VERSION": "1", "PROPOSED": "", "DROP": ""},
        git="exit 1",  # the candidate branch is already deleted
        gh='case "$*" in *"list "*sync-problem*) echo 5;; *"list "*candidate*) echo 6;; esac',
    )
    assert result.returncode == 0
    assert [c.split(" --")[0] for c in calls if "close" in c] == [
        "gh issue close 5",
        "gh issue close 6",
    ]


SHA = "a" * 40
REVIEW = "Ask for review of a stack resolved by hand"


def _ship(body: str, status: int = 0, git: str = "") -> tuple[int, list[str], str]:
    result, calls, output = _trace(
        "ship",
        "ship",
        "Publish the candidate this issue names",
        env={"BODY": body, "NUM": "7"},
        python=f"exit {status}",
        git=git,
    )
    return result.returncode, calls, output


def test_the_issue_the_sync_writes_is_one_that_ship_can_read() -> None:
    result, _, _ = _trace(
        "sync",
        "publish",
        REVIEW,
        env={"HEAD": SHA, "VERSION": "1"},
        files={"report.md": "the report\n"},
        gh='[ "$1 $2" != "issue create" ] || cat body.md',
    )
    assert "the report" in result.stdout
    rc, calls, _ = _ship(result.stdout)
    assert rc == 0 and any(c.endswith(f"--candidate {SHA}") for c in calls)


def test_ship_publishes_exactly_the_candidate_the_issue_names() -> None:
    rc, calls, _ = _ship(f"text\r\n<!-- candidate: {SHA} -->\r\n")
    assert rc == 0
    assert f"python -m minibwa_dist.cli publish --remote origin --candidate {SHA}" in calls
    assert any(c.startswith("gh issue close 7") for c in calls)


@pytest.mark.parametrize(
    "body",
    [
        "no marker",
        f"<!-- candidate: {SHA} -->\n<!-- candidate: {'b' * 40} -->",
        "<!-- candidate: abc -->",
    ],
)
def test_ship_refuses_an_issue_without_exactly_one_candidate(body: str) -> None:
    rc, calls, _ = _ship(body)
    assert (rc, calls) == (1, [])


def test_ship_leaves_the_issue_open_when_a_branch_moved() -> None:
    rc, calls, output = _ship(f"<!-- candidate: {SHA} -->", status=4)
    assert (rc, output) == (4, "explained=true\n")
    assert "gh issue edit 7 --remove-label ship" in calls
    assert not any("close" in c or "--delete" in c for c in calls)


def test_ship_can_be_rerun_after_it_published() -> None:
    """The candidate branch is gone then, but the commit is on `dist`."""
    gone = 'case "$1" in fetch|push) exit 1;; esac'
    rc, calls, _ = _ship(f"<!-- candidate: {SHA} -->", git=gone)
    assert rc == 0 and any(c.startswith("gh issue close 7") for c in calls)
    rc, calls, _ = _ship(f"<!-- candidate: {SHA} -->", git="exit 1")
    assert rc != 0 and not any("publish" in c for c in calls)


def test_ship_acts_only_on_an_open_issue_the_sync_wrote() -> None:
    assert _condition("ship", "ship") == (
        "github.event.label.name == 'ship' && github.event.issue.state == 'open' && "
        "github.event.issue.user.login == 'github-actions[bot]' && "
        "contains(github.event.issue.labels.*.name, 'candidate')"
    )


def test_a_ship_that_fails_says_so_once() -> None:
    step = "Say on the issue that shipping failed"
    assert _condition("ship", "ship", step) == (
        "failure() && steps.publish.outputs.explained != 'true'"
    )
    _, calls, _ = _trace("ship", "ship", step, env={"NUM": "7", "RUN_URL": "url"})
    assert calls[0] == "gh issue edit 7 --remove-label ship"
    assert calls[1].startswith("gh issue comment 7 --body Shipping did not finish: url.")


@pytest.mark.parametrize(("head", "expected"), [("", ""), ("abc", " --head abc")])
def test_a_push_checks_the_stack_and_a_pr_checks_its_commit(head: str, expected: str) -> None:
    step = "Check the PR is one well-formed feature commit, or after a merge, the stack"
    env = {"HEAD_SHA": head, "UPSTREAM_URL": "url", "UPSTREAM_BRANCH": "master"}
    assert _condition("test", "stack") is None
    _, calls, _ = _trace("test", "stack", step, env=env)
    assert calls[-1].endswith(f"--current origin/feature-stack{expected}")


@pytest.mark.parametrize(
    ("body", "found", "expected"),
    [
        ("x", "", "create --title T --body-file body"),
        ("x", "7", "edit 7 --body-file body"),
        ("", "7", "close 7 --comment Nothing left to report."),
        ("", "", None),
    ],
)
def test_report_issue_keeps_one_issue_per_title(
    body: str, found: str, expected: str | None, tmp_path: Path
) -> None:
    issues = [{"number": 3, "title": "T and more"}]
    issues += [{"number": int(found), "title": "T"}] if found else []
    log = tmp_path / "calls"
    gh = f"""if [ "$2" = list ]; then echo '{json.dumps(issues)}'; else echo "$*" >> "{log}"; fi"""
    script = f"sh {ROOT}/minibwa_dist/report-issue.sh T body"
    assert _sh(script, stubs={"gh": gh}, cwd_files={"body": body}).returncode == 0
    calls = log.read_text().splitlines() if log.exists() else []
    assert calls == ([f"issue {expected}"] if expected else [])


def _reconcile(step: str, *, env: dict[str, str] | None = None, **rec: object) -> str:
    """The body a reconcile step passes to report-issue.sh."""
    script = _run(_parsed("reconcile"), "reconcile", step).replace("/tmp/", "./")
    result = _sh(
        script,
        stubs={"sh": 'echo "title: $2"; cat "$3"', "date": "echo 01"},
        cwd_files={"rec.json": json.dumps(rec)},
        extra_env=env,
    )
    assert result.returncode == 0, result.stderr
    return result.stdout.partition("\n")[2]


def test_reconcile_reports_what_changed_and_nothing_otherwise() -> None:
    step = "Report statuses that are out of date"
    changes = [{"feature": "a", "old": "open", "new": n} for n in ("merged", "rejected")]
    merged, rejected = _reconcile(step, changes=changes).splitlines()
    assert "`drop=a`" in merged and "features/a.toml" in rejected
    assert _reconcile(step, changes=[]) == ""


def test_reconcile_lists_features_never_offered_and_nothing_otherwise() -> None:
    step = "List features never offered upstream, once a month"
    assert "- [ ] `b`\n" in _reconcile(step, nominations=["b"])
    assert _reconcile(step, nominations=[]) == ""


def test_reconcile_files_an_issue_when_it_fails_and_closes_it_later() -> None:
    step = "File an issue on failure, or close the last one"
    assert _condition("reconcile", "reconcile", step) == "always()"
    assert "url" in _reconcile(step, env={"STATUS": "failure", "RUN_URL": "url"})
    assert _reconcile(step, env={"STATUS": "success", "RUN_URL": "url"}) == ""


def test_reconcile_compares_with_the_live_prs() -> None:
    result, calls, _ = _trace(
        "reconcile",
        "reconcile",
        "Compare recorded statuses with the live PRs",
        env={},
        python='case "$*" in *upstream-prs) echo 20;; *) cat prs.json;; esac',
        gh="""echo '{"20": "merged"}'""",
    )
    assert "gh pr view 20 --repo lh3/minibwa" in calls[1]
    assert json.loads(result.stdout) == {"20": "merged"}


def test_every_action_is_pinned_to_a_commit() -> None:
    for path in WORKFLOWS.glob("distro-*.yml"):
        for use in re.findall(r"uses: (\S+)", path.read_text()):
            assert use.startswith("./") or re.search(r"@[0-9a-f]{40}$", use), f"{path.name}: {use}"


def test_the_suites_fit_inside_the_job_timeout() -> None:
    """Otherwise the runner kills the job first and nothing says which suite hung."""
    cap = int(_parsed("gate")["jobs"]["identity"]["timeout-minutes"])
    # The builds and the comparison with stock need the rest.
    assert _ALL_SUITES_TIMEOUT_S <= (cap - 15) * 60


def test_a_failed_gate_fails_the_step() -> None:
    script = _run(_parsed("gate"), "identity", "Output gates")
    assert _sh(script, stubs={"python": "exit 1"}).returncode == 1


def test_a_release_is_gated_before_anything_is_pushed() -> None:
    jobs = _release()["jobs"]
    sha = "${{ needs.base.outputs.sha }}"
    assert jobs["gate"]["uses"] == "./.github/workflows/distro-gate.yml"
    assert jobs["gate"]["with"]["ref"] == sha
    assert jobs["release"]["needs"] == "[base, gate]"
    assert jobs["release"]["steps"][0]["with"]["ref"] == sha
    assert "contents" not in str(jobs["gate"]) and jobs["base"]["permissions"]["contents"] == "read"
    for job in jobs.values():
        for step in [job, *job.get("steps", [])]:
            assert "if" not in step and "continue-on-error" not in step
    names = [step.get("name", step.get("uses", "")) for step in jobs["release"]["steps"]]
    build = names.index("Build it and check the version it reports")
    assert build < names.index("Tag and push") < len(names) - 1


@pytest.mark.parametrize(("reported", "expected"), [("0.6-nh13.1", 0), ("0.6", 1)])
def test_a_release_that_reports_the_wrong_version_stops(reported: str, expected: int) -> None:
    result = _sh(
        _run(_release(), "release", "Build it and check the version it reports"),
        stubs={"make": "", "nproc": "echo 1"},
        cwd_executables={"minibwa": f"echo {reported}"},
        extra_env={"VERSION": "0.6-nh13.1"},
    )
    assert result.returncode == expected


def test_the_release_lineage_guard_compares_the_recorded_assembly_base() -> None:
    """`git merge-base --is-ancestor "$TAG" HEAD` used to stand here, and it
    passes for exactly the case the step's own comment says it prevents:
    any dist built after v0.6 still contains v0.6. Ancestry cannot express "assembled at this
    tag"; an equal sha can.

    Mutation this guards: the mismatch branch's `exit 1` is dropped, so a
    `dist` assembled from the wrong base would release anyway.
    """
    text = _run(_release(), "base", "Confirm dist was assembled from the requested upstream commit")
    # The untagged path does ask `--is-ancestor "$BASE" upstream/master` -- a
    # different question (is the base on lh3 master at all). What must not come
    # back is ancestry of the tag standing in for equality with it.
    assert 'merge-base --is-ancestor "$TAG"' not in _executable(text)
    assert "jq -r '.base // empty' dist-manifest.json" in text
    assert 'git rev-parse "${TAG}^{commit}"' in text
    assert '[ "$BASE" = "$TAG_SHA" ]' in text

    git_stub = """
    case "$1" in
      fetch) exit 0 ;;
      remote) exit 0 ;;
      rev-parse) echo "${TAG_SHA_STUB:?}"; exit 0 ;;
      *) echo "unexpected git $*" >&2; exit 99 ;;
    esac
    """
    result = _sh(
        text,
        stubs={"git": git_stub},
        cwd_files={"dist-manifest.json": json.dumps({"base": "aaaaaaaaaaaa"})},
        extra_env={"TAG": "v0.6", "TAG_SHA_STUB": "bbbbbbbbbbbb"},
    )
    assert result.returncode == 1, (
        f"a base/tag mismatch must fail the release: rc={result.returncode}, {result.stderr}"
    )


def test_the_tagged_release_path_uses_the_tag_itself() -> None:
    script = _run(
        _release(), "base", "Confirm dist was assembled from the requested upstream commit"
    )
    base = "a" * 40
    result = _sh(
        script,
        stubs={"git": f'[ "$1" != rev-parse ] || echo {base}'},
        cwd_files={"dist-manifest.json": json.dumps({"base": base})},
        extra_env={"TAG": "v0.6", "BASE_SHA": "", "GITHUB_OUTPUT": "/dev/stdout"},
    )
    assert result.stdout.splitlines() == [
        f"sha={base}",
        "nearest_tag=v0.6",
        "upstream_ref=",
        "version_base=0.6",
    ]


_UNTAGGED_GIT_STUB = """
case "$1" in
  fetch|remote) exit 0 ;;
  rev-parse) echo "${WANT_STUB:?}"; exit 0 ;;
  merge-base) exit "${MERGE_BASE_EXIT:-0}" ;;
  describe)
    case "$*" in
      *--exact-match*) [ -n "${EXACT_TAG:-}" ] && { echo "$EXACT_TAG"; exit 0; }; exit 128 ;;
      *) echo v0.7; exit 0 ;;
    esac ;;
  *) echo "unexpected git $*" >&2; exit 99 ;;
esac
"""


def _untagged_lineage(**env: str) -> tuple[subprocess.CompletedProcess[str], str]:
    """Run the lineage step on the untagged (`base_sha`) path against stubs, and
    return the result plus what it wrote to `$GITHUB_OUTPUT`.
    """
    script = _run(
        _release(), "base", "Confirm dist was assembled from the requested upstream commit"
    )
    output = _mktemp_path()
    base = "a" * 40
    result = _sh(
        script,
        stubs={
            "git": _UNTAGGED_GIT_STUB,
            "python": 'case "$*" in *upstream-version*) echo "${PY_VERSION-0.7-r427}"; '
            'exit "${PY_EXIT:-0}" ;; esac; exit 99',
        },
        cwd_files={"dist-manifest.json": json.dumps({"base": base})},
        extra_env={
            "TAG": "",
            "BASE_SHA": base[:7],
            "WANT_STUB": base,
            "GITHUB_OUTPUT": str(output),
            **env,
        },
    )
    written = output.read_text()
    output.unlink(missing_ok=True)
    return result, written


def test_the_untagged_release_path_exports_the_upstream_version() -> None:
    result, written = _untagged_lineage()
    lines = written.splitlines()
    assert result.returncode == 0, result.stderr
    assert "version_base=0.7-r427" in lines
    assert "nearest_tag=v0.7" in lines
    assert "upstream_ref=" + "a" * 40 in lines


def test_the_untagged_release_path_refuses_a_base_the_operator_did_not_name() -> None:
    """`dist` can be re-shipped between review and dispatch; the release must
    be of the commit the operator saw.
    """
    result, _ = _untagged_lineage(WANT_STUB="b" * 40)
    assert result.returncode == 1, result.stderr


def test_the_untagged_release_path_refuses_a_base_off_upstream_master() -> None:
    result, _ = _untagged_lineage(MERGE_BASE_EXIT="1")
    assert result.returncode == 1, result.stderr
    assert "not on lh3/minibwa master" in result.stderr


def test_the_untagged_release_path_refuses_a_base_that_is_a_tag() -> None:
    """One commit, one tag family: a tagged base must release as v<tag>-nh13.N."""
    result, _ = _untagged_lineage(EXACT_TAG="v0.7")
    assert result.returncode == 1, result.stderr
    assert "upstream_tag=v0.7" in result.stderr


def test_the_untagged_release_path_propagates_a_version_mismatch() -> None:
    """`upstream-version` fails on a `maj.min` ahead of the nearest tag; a
    failure inside `$(...)` must still stop the step.
    """
    result, written = _untagged_lineage(PY_VERSION="", PY_EXIT="1")
    assert result.returncode == 1, result.stderr
    assert "version_base" not in written


def test_the_release_refuses_a_tag_that_already_exists_before_building() -> None:
    """A collision found by `git tag` after a 20-minute build is a wasted run;
    a network failure must not read as "no such tag".
    """
    script = _run(_release(), "base", "Choose the version")
    stubs = {
        "git": 'case "$1" in ls-remote) exit "${LS_EXIT:?}" ;; *) exit 0 ;; esac',
    }
    env = {"VERSION_BASE": "0.7-r427", "REV": "1", "GITHUB_OUTPUT": "/dev/stdout"}

    exists = _sh(script, stubs=stubs, extra_env={**env, "LS_EXIT": "0"})
    assert exists.returncode == 1 and "already exists" in exists.stderr

    failed = _sh(script, stubs=stubs, extra_env={**env, "LS_EXIT": "128"})
    assert failed.returncode == 128, failed.stderr

    absent = _sh(script, stubs=stubs, extra_env={**env, "LS_EXIT": "2"})
    assert (absent.returncode, absent.stdout) == (0, "version=0.7-r427-nh13.1\n"), absent.stderr


def test_the_release_validates_its_dispatch_inputs() -> None:
    """workflow_dispatch inputs are attacker-controllable text; the job hoists
    them to env to keep them out of the Actions template, then feeds them to a
    version string, a filename and `git tag`.

    Mutation this guards: any validation arm stops exiting and just echoes
    instead -- so a `$REV`/`$TAG`/`$BASE_SHA` that fails validation would sail
    through to `git tag` anyway. Each arm is exercised on its own bad input,
    with the other inputs held valid, so a mutation in any one is caught.
    """
    script = _run(_release(), "base", "Validate the dispatch inputs")
    # Whitespace-tolerant, not a literal substring: incidental spacing around
    # `in` is not the thing under test, the patterns themselves are.
    assert re.search(r"case \"\$REV\" in\s+''\|\*\[!0-9\]\*\)", script)
    assert re.search(r"case \"\$TAG\" in\s+\*\[!A-Za-z0-9\._-\]\*\)", script)
    assert re.search(r"case \"\$BASE_SHA\" in\s+\*\[!0-9a-f\]\*\)", script)

    sha = {"REV": "1", "TAG": "", "BASE_SHA": "74bdd48"}
    assert _sh(script, stubs={}, extra_env=sha).returncode == 0, "a short sha is valid"
    both = {**sha, "TAG": "v0.6"}
    assert _sh(script, stubs={}, extra_env=both).returncode != 0, "tag and sha together"
    neither = {**sha, "BASE_SHA": ""}
    assert _sh(script, stubs={}, extra_env=neither).returncode != 0, "no base at all"
    for bad in ("74BDD48", "74bd", "74bdd48;x", "a" * 41):
        env = {**sha, "BASE_SHA": bad}
        assert _sh(script, stubs={}, extra_env=env).returncode != 0, f"bad sha {bad!r}"

    bad_rev = _sh(
        script, stubs={}, extra_env={"REV": "not-a-number", "TAG": "v0.6", "BASE_SHA": ""}
    )
    assert bad_rev.returncode != 0, "a non-numeric revision must fail validation"

    bad_tag = _sh(script, stubs={}, extra_env={"REV": "1", "TAG": "v0.6; rm -rf /", "BASE_SHA": ""})
    assert bad_tag.returncode != 0, "a tag with disallowed characters must fail validation"

    both_valid = _sh(script, stubs={}, extra_env={"REV": "1", "TAG": "v0.6", "BASE_SHA": ""})
    assert both_valid.returncode == 0, "valid inputs must not be rejected"
