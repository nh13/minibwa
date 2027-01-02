# minibwa_dist: maintaining the distribution

`nh13/minibwa` is a downstream distribution of [lh3/minibwa](https://github.com/lh3/minibwa): upstream plus the changes upstream declined or has not taken yet. The `README.md` at the root is for people who use it. This file is for whoever maintains it.

## How it works

`feature-stack` is upstream `master` with one commit per feature on top. Each night `distro-sync` rebases that stack onto current upstream, builds it, checks the output against stock minibwa, and publishes the result to `dist`.

```
lh3/master ─► feature-stack (one commit per feature) ─► gates ─► dist ─► release tag
```

| branch | what it is | who writes it |
|---|---|---|
| `master` | copy of `lh3/master` | `distro-sync` only |
| `feature-stack` | the features; PRs target it | merged PRs, then `distro-sync` rebases it |
| `dist` | the last published build: the stack plus one commit of generated files | `distro-sync` and `distro-ship` only |
| `candidate/<sha>` | a build being checked or waiting for review | the workflows |

`feature-stack` and `dist` are both force-pushed. Every published build is tagged `published/<date>-<sha>`, so nothing is lost when they move. Users should install a release tag.

Merging a PR does not publish anything. The next sync does, and only if every gate passes. To publish sooner:

```sh
gh workflow run distro-sync.yml --repo nh13/minibwa
```

## Adding a feature

1. Branch from the stack and make **one commit**.

   ```sh
   git fetch nh13 feature-stack
   git worktree add ../my-feature -b feat/my-feature nh13/feature-stack
   ```

2. Include a settings file, `minibwa_dist/features/my-feature.toml`:

   ```toml
   title = "What changes, in a few words"
   kind = "speed"              # speed, fix, option or tooling
   output = "identical"        # see the table below
   summary = "What it does, and the measured gain if there is one"
   tests = ["test/my-feature/test-*.sh"]   # optional: shell suites to run
   upstream = { status = "unsubmitted" }
   ```

3. End the commit message with the trailer `Feature: my-feature`. The name must match the file.
4. Open the PR with `--repo nh13/minibwa --base feature-stack`. Merge it with "Squash" or "Rebase".

The settings file travels with the feature, so the stack is the list of features and its order is the build order. When offering a feature to lh3, leave the settings file and the trailer out.

| `output` | meaning | what the gates do |
|---|---|---|
| `identical` | same output as upstream, always | any differing SAM record fails |
| `conditional` | same output unless a condition holds; needs `condition` and `negative` | checks the case where the condition does not hold |
| `changes-output` | always different | always fails: nothing can measure it yet |

These fields sort and describe the feature in `FEATURES.md`. `title` and `kind` go together, and a `conditional` feature that has them also needs `trigger`. A feature without them is listed under a "not sorted yet" heading. Write `title` and `summary` with a capital, as they are printed unchanged.

| field | meaning |
|---|---|
| `trigger` | why the output can differ: `default` (ordinary use), `stock-error` (only where stock is wrong) or `new-option` |
| `options` | the command-line options the feature adds; required for `new-option` |
| `restore` | how to get stock's output or behaviour back, if there is a way |
| `behaviour` | what differs apart from the records, such as memory use or the exit status |

`upstream.status` is `unsubmitted`, `open` or `rejected`, with `pr = N` for the lh3 PR; `open` requires it. Set `upstreamable = false` for work that should never be offered.

### Updating a PR

When upstream moves, the sync rebases the stack, and an open PR then shows the stack's old commits beside its own. Move your one commit onto the new stack:

```sh
git fetch nh13 feature-stack
git rebase --onto nh13/feature-stack HEAD^
git push --force-with-lease nh13 HEAD
```

## Fixing a feature

Open a PR with one commit carrying the same `Feature:` trailer. It lands on top of the stack, and the sync folds it into the feature's own commit the next time upstream moves. A fix that would conflict with a later feature stays where it is, and the run summary says so.

If a merge loses the trailer, `distro-test` fails on `feature-stack` and no sync can run. Put it back with `git commit --amend` and `git push --force-with-lease nh13 HEAD:feature-stack`.

## Removing a feature

```sh
gh workflow run distro-sync.yml --repo nh13/minibwa -f drop=my-feature
```

This removes its commits, and its settings with them. If a later feature needs it, the run fails and its log names that feature; take `my-feature` out by hand, as below. To record why an idea did not work, add it to `withdrawn.toml`, which fills the last section of `FEATURES.md`. Give it a `report` (a file in `reports/`) or the `pr` on the fork. Never delete a branch that `withdrawn.toml` names, because it is what lets a reader check the result.

`distro-reconcile` checks weekly for features upstream has merged and lists them in an issue.

## When a feature stops applying

The sync files an issue naming the feature and the files, and publishes nothing. Resolve it on a new branch:

```sh
git fetch nh13 feature-stack && git fetch origin master
git switch -c resolve/my-feature nh13/feature-stack
git rebase origin/master          # fix the conflict, git add, git rebase --continue
make -j8                          # check that it builds
git push nh13 resolve/my-feature
gh workflow run distro-sync.yml --repo nh13/minibwa -f proposed=resolve/my-feature
```

Usually the right resolution is upstream's new code with the feature's change applied to it again. Keep each commit's author date and subject, because the sync uses them to notice a commit that went missing.

When the gates pass, the run opens an issue labelled `candidate` that shows how each commit changed. Review that, then add the `ship` label to publish exactly that build. If a PR lands first, shipping refuses. Fetch, `git cherry-pick` the commit that landed onto your branch, push it and dispatch again.

Use the same steps to reorder features or rewrite one.

## When upstream changes its own workflow

GitHub does not let the bot push a commit that changes a file in `.github/workflows`, so the sync fails with "refusing to allow a GitHub App to create or update workflow". Push the mirror yourself, then start the sync again:

```sh
git fetch origin master && git push nh13 origin/master:master
gh workflow run distro-sync.yml --repo nh13/minibwa
```

For the same reason, never edit upstream's `build.yml` in a feature. List its tests under `tests` instead.

## The gates

`distro-gate.yml` runs on every PR and every candidate, on x86 and arm64:

- **Byte identity.** Aligns the chrM fixture with this build and with stock, in five modes: default, `-u`, `-b MD`, `--eqx` and single-end. A new mode must change stock's output, or it would only repeat another one.
- **Feature suites.** Runs every script that a feature's `tests` patterns match, from the root of the checkout. `MB_STOCK` and `BASELINE` both name the stock binary, for suites that compare with it.
- **cp_occ.** Builds with `B2=1` against a pinned bwa-mem3 and runs `make test-b2`, if `cp-occ-backend` is on the stack.
- **Without OpenMP.** Builds with `omp=0`.
- **zlib-ng.** Builds with `ZLIBNG` against a pinned zlib-ng, which the other builds do not use, and runs `test/zlib-ng`.

What they do not cover:

- The fixture has about 2,000 records on one contig, all 151 bp pairs. No long reads, and no secondary alignments.
- A `conditional` feature with no suite is checked only with its condition off.
- SIMD kernels are picked at run time, so AVX-512 code runs only if the machine has it. The run summary says.

## Generated files

The last commit of `dist` holds what the sync generates: `FEATURES.md`, the front page of `README.md`, the version in `minibwa.h`, and `dist-manifest.json`. `feature-stack` has no copy of the first, and its `README.md` holds only upstream's text and the features' own edits. Publishing adds the block with our badges and summary, removes upstream's badges for its downloads, packages and build, and changes the `git clone` address to this repository. If upstream rewords one of those lines, it is published as it is, and a test in `test_render.py` fails on the next PR.

## Releases

Upstream's `v0.6` becomes `v0.6-nh13.1`; another release of the same base is `v0.6-nh13.2`.

```sh
gh workflow run distro-release.yml --repo nh13/minibwa -f upstream_tag=v0.6 -f revision=1
```

The sync only builds on upstream's newest commit, so this works until the first sync after upstream moves past the tag. From then on, give the commit that `dist` is built on, which is `.base` in `dist-manifest.json`:

```sh
gh workflow run distro-release.yml --repo nh13/minibwa -f base_sha=74bdd48 -f revision=1
```

Each release needs its own benchmark numbers. To add them:

1. Choose the version, and measure the current `dist` against stock built from the same upstream commit.
2. In a PR with `Feature: ops-distro`, add `minibwa_dist/bench/<version>.toml`:

   ```toml
   measured = 2027-01-15
   commit = "<full sha of the dist commit that was measured>"
   setup = "Time of stock lh3/minibwa r429 divided by time of this build; hg38, `-t 16`, 3 runs"
   columns = ["reads", "M3 Ultra", "x86 (AVX-512)"]
   rows = [["WGS, 2x150 bp", "1.0x", "1.0x"]]
   ```

3. Merge it, let the sync publish it, then start the release.

`distro-release` stops if the file is missing, or if the code has changed since `commit`. Changes to documentation, tests and the version don't count. The release notes show the release's own numbers, and the front page shows the newest ones with the version they belong to. From the sync that publishes the file until the release is tagged, the front page therefore names a release that doesn't exist yet.

Giving `base_sha` produces a version such as `v0.7-r427-nh13.1`, taken from upstream's `MB_VERSION`. It sorts after every `v0.7-nh13.N` and before `v0.8-nh13.1`. `distro-release` runs every gate before it creates the tag.

`MB_VERSION` ends up in the `@PG VN:` tag, so any SAM file can be traced to its build. Unreleased builds are `<upstream>-nh13.dev+<sha>`, where the sha is the tip of the stack.

## Workflows

| file | trigger | does |
|---|---|---|
| `distro-sync.yml` | daily at 06:17 UTC, or by hand | rebase, gate, publish |
| `distro-gate.yml` | called by the others | the gates above |
| `distro-ship.yml` | `ship` label on a `candidate` issue | publish that candidate |
| `distro-test.yml` | PR to `feature-stack` | tooling tests, the one-commit check, the gates; after a merge, a check of the stack |
| `distro-reconcile.yml` | weekly | report out-of-date upstream statuses |
| `distro-release.yml` | by hand | build, gate, tag and publish a release |

GitHub runs scheduled, dispatched and issue-triggered workflows from the default branch, `dist`. A workflow change therefore takes effect only after the sync that publishes it, and that sync still runs the old version. If the old version cannot finish, run the stack's own:

```sh
gh workflow run distro-sync.yml --repo nh13/minibwa --ref feature-stack
```

The `candidate` and `publish` commands also work locally, but `publish` checks no gates.

## Recovering `dist`

Point it at the last good build. The next sync starts again from `feature-stack`, so fix that too if it holds the problem.

```sh
git fetch nh13 --tags
git push --force-with-lease nh13 published/<date>-<sha>:refs/heads/dist
```

## If upstream rewrites its history

Nothing here handles a force-push to `lh3/master`; the sync fails on the mirror. Move the stack by hand, where `<old>` is `.base` in `dist-manifest.json`:

```sh
git fetch origin master && git fetch nh13 feature-stack
git switch -c rewritten nh13/feature-stack && git rebase --onto origin/master <old>
git push --force-with-lease nh13 origin/master:master rewritten:feature-stack
```

## CodeRabbit

CodeRabbit reviews PRs to the default branch only, unless `.coderabbit.yaml` lists other bases. A PR to `master` cannot carry that file, so the repository's configuration source must stay set to Custom → `dist`.

## Code

```
minibwa_dist/
  features/       settings, one file per feature
  withdrawn.toml  ideas that were not shipped
  bench/          benchmark numbers, one file per release
  manifest.py     read and check the settings
  stack.py        read, check, rebase, fold and drop commits
  candidate.py    build and publish a candidate
  gates.py        compare output with stock, run the feature suites
  bench.py        read the benchmark numbers, check that they fit a release
  render.py       README block, FEATURES.md, release notes
  reconcile.py    compare recorded statuses with the live PRs
  version.py      read and set MB_VERSION
  cli.py          the commands the workflows call
  report-issue.sh file, update or close the issue for one report
  tests/          no network; git repositories are made in temporary directories
```

Standard library only. Run it with `pixi exec -s python=3.12 -s pytest -s ruff <cmd>`.
