# Releasing Varmapack

Use the scripts and guide on current main, even when resuming an older
release. Build the archives from a separate checkout of the verified tag.
The GitHub source release covers C and MATLAB. Python goes to TestPyPI and
PyPI, and the R package goes to CRAN. Publish only to requested channels.

## Start or resume

Confirm the target version and channels. See [first time setup](#first-time-setup).
For a fresh clone use `git clone https://github.com/jonasson2/varmapack.git`.
From the main checkout, set these variables in each new shell, replacing
the example version. Use the remote for jonasson2/varmapack as `upstream`.

    version=0.2.1
    tag=v$version
    repo=jonasson2/varmapack
    upstream=origin
    src="$PWD/../varmapack-$version"
    out="$PWD/nogit/release-$version"
    tarball="$out/varmapack_${version}.tar.gz"
    sdist="$out/varmapack-$version.tar.gz"
    tools="$PWD/.venv/bin/python"
    mkdir -p "$out"

Check the handoff, local changes, tags, release drafts, Actions runs and open
PRs before repeating any work. Verify that the remote points to the right repo.

    git remote -v
    gh auth status
    git fetch "$upstream" main --tags
    scripts/release-status.sh --version "$version"
    git ls-remote --tags "$upstream" "refs/tags/$tag" "refs/tags/$tag^{}"
    gh release list -R "$repo" --limit 20

Stop on a failed check. Status is read-only. A missing tag is normal before
tagging. Resolve unknown results before acting on that channel. Inspect
the target release and any draft in GitHub. Check the maintainer's mail
and [CRAN incoming](https://cran.r-project.org/incoming/) before uploading.
A registry can lag behind a submission. Get the [handoff](#handoff) and
restore any existing candidate files in `$out`. Compare local and remote
tag commits with the recorded SHA. Resolve any discrepancy before continuing.

| State | Next step |
| --- | --- |
| No reviewed commit | [Prepare locally](#prepare-locally), resuming an interrupted bump if needed |
| Candidate on upstream main | [Verify the trial](#github) for its exact SHA |
| Local tag only | Verify the SHA and push just that tag |
| Remote tag or draft | Inspect `gh release view "$tag" -R "$repo"` and publish once |
| Published on GitHub | [Verify tagged source](#tagged-source) and resume outstanding channels |
| Partial Python upload | Verify the manifest and index digests, upload only missing files |
| CRAN report or confirmation pending | Follow up with the listed maintainer and wait for the result |

## First time setup

Follow [Fresh checkout](DEVELOPMENT.md#fresh-checkout) and the
[R setup](DEVELOPMENT.md#r-package). In each shell activate `.venv` and
restore the Randompack environment variables. Install the GitHub CLI and
sign in with `gh auth login`. Keep credentials out of Git and the handoff.

- GitHub publication and Actions dispatch need upstream write access.
- TestPyPI and PyPI require separate project access and tokens. Use
  `__token__` as the Twine username and supply each token securely at
  the prompt or through a credential manager.
- Arrange access to current R-release or R-patched and R-devel. The
  maintainer in `r-package/DESCRIPTION` receives Win-Builder reports
  and must confirm the CRAN submission. Coordinate this before starting.

## Prepare locally

For a new version start on clean, up-to-date main. Check the required
Randompack C release and the published Python and R dependency versions.
Check the minimums in the root build, `python/pyproject.toml` and
`r-package/DESCRIPTION` against the APIs used. Record what you tested.

    git pull --ff-only "$upstream" main
    git status --short
    pkg-config --modversion randompack
    uv pip show randompack
    Rscript --vanilla -e 'packageVersion("randompack")'
    scripts/set_version.sh "$version"

The setter checks all fields, updates both Meson files, the public header,
Python metadata and lock entry, R DESCRIPTION and VERSION, then runs both
sync scripts. After an interruption inspect the diff, fix the cause and
repeat the same command. Fields at either the old or requested version are
accepted. Investigate a third version before editing. Never edit either
copy of the C sources by hand.

Move the unreleased notes under exactly `## X.Y.Z` in `CHANGELOG.md` and
update `r-package/NEWS.md`. If Python dependencies changed, run
`uv lock --directory python` and review the resolution. Regenerate
documentation and reinstall the editable package.

    scripts/generate-readme.sh
    Rscript --vanilla -e 'devtools::document("r-package")'
    Rscript --vanilla -e 'devtools::build_readme("r-package")'
    meson setup build --reconfigure --buildtype=release
    uv pip install -e python --no-build-isolation
    scripts/test-all.sh -q
    git diff --check
    git status --short

Review the diff, including generated files. Commit the candidate, then test
a clean checkout of that commit following the development setup. Run

    scripts/test-all.sh -c
    git status --short
    commit=$(git rev-parse HEAD)

Verify the tree stayed clean. Also run changed documentation examples.
If MATLAB is on a separate host, have that maintainer build and test
the public gateways from this SHA as described in [Development](DEVELOPMENT.md)
and record the result. Record any missing coverage. Push the tested commit to
upstream main through the project's normal review process. If merging changes
the SHA, rerun the checks on the resulting commit.

## GitHub

Set `commit` to the full tested SHA from the handoff. Run the trial from
that checkout on main. Skip dispatch if a passing trial is already recorded
for that SHA.

    git fetch "$upstream" main
    test "$(git rev-parse HEAD)" = "$commit"
    test "$(git rev-parse FETCH_HEAD)" = "$commit"
    test "$(git show "$commit:VERSION")" = "$version"
    gh workflow run python-wheels.yml -R "$repo" --ref main -f build='cp313-*'
    gh run list -R "$repo" --workflow python-wheels.yml --branch main --commit "$commit"

Wait for completion. Check the selector and run link. The CPython 3.14-only
Linux ARM64 job may produce no wheels in this trial. All six jobs must pass.

    python3 scripts/release.py check-trial
    git show "$commit:CHANGELOG.md" | awk -v h="## $version" '
      /^## / {show = ($0 == h); next} show' > "$out/notes.md"
    grep -q '[^[:space:]]' "$out/notes.md"
    cat "$out/notes.md"

Review the notes. If fixes are needed, test and repeat the trial on the
new commit. For a previously completed trial on an older SHA, inspect
`gh run view RUN_ID -R "$repo" --json headSha,headBranch,event,jobs,conclusion`
and verify that the commit remains on main with
`git merge-base --is-ancestor "$commit" FETCH_HEAD`.

Run only the missing steps. For an existing tag, verify that
`git rev-parse "refs/tags/$tag^{commit}"` equals `$commit`. Never move a tag.

    git tag -a "$tag" "$commit" -m "Varmapack $version"
    git push "$upstream" "refs/tags/$tag"
    gh release create "$tag" -R "$repo" --verify-tag \
      --title "Varmapack $version" --notes-file "$out/notes.md"

For an existing draft use `gh release edit "$tag" -R "$repo" --draft=false --verify-tag`
in place of creation. Publishing starts the full
[wheel workflow](.github/workflows/python-wheels.yml). Pushing a tag alone
does not start it. PyPI publication is manual. Use a new version for fixes
after publication.

## Tagged source

Create the worktree once. Reuse it only after checking the commit, VERSION
and clean status against the handoff. Keep running commands from main.

    git worktree add --detach "$src" "refs/tags/$tag"
    git rev-parse "refs/tags/$tag^{commit}"
    git -C "$src" rev-parse HEAD
    cat "$src/VERSION"
    git -C "$src" status --short

The following channels can proceed independently. Preserve the exact files
and check results as described under [Handoff](#handoff).

## Python wheels and PyPI

Inspect the latest run and all jobs. Release artifacts expire after seven days.

    gh run list -R "$repo" --workflow python-wheels.yml --branch "$tag" \
      --commit "$(git -C "$src" rev-parse HEAD)"

For a failure, inspect `gh run view RUN_ID -R "$repo" --log-failed`. Retry
transient failures with `gh run rerun RUN_ID -R "$repo" --failed`. If artifacts
expired before collection, `scripts/wheel-build.sh --version "$version"`
dispatches a full manual build on the verified upstream tag. Wait for it
and use `--manual` on the download command only for this recovery.
A trial on main is never a release build.

For a new candidate run each missing step once. If a manifest already exists,
retrieve the original files and manifest, then skip to verification.
Rebuilding from the same tag may change the bytes.

    scripts/wheel-download.sh --version "$version"
    test -e "$sdist" || "$tools" -m build --sdist --outdir "$out" "$src/python"
    "$tools" -m twine check --strict "$sdist" "$out"/wheels/*.whl
    scripts/smoke-python.sh "$version" sdist
    python3 scripts/release.py check-dist --version "$version" --record

The downloader checks the latest run for the event, tag, SHA and six jobs.
It stages and verifies 25 wheels for CPython 3.10–3.14 on Linux x86_64 and
ARM64, macOS x86_64 and ARM64, and Windows AMD64. Linux ARM64 splits 3.14
into a separate artifact. No musllinux or free-threaded builds are expected.
Existing wheel directories and manifests are protected. Preserve the sdist,
`wheels/` and `SHA256SUMS` together in the handoff.

Verify before each upload. Pass only the named Python sdist and wheels
to Twine. Allow time for each index to update before checking it.

    python3 scripts/release.py check-dist --version "$version" &&
      "$tools" -m twine upload --repository testpypi "$sdist" "$out"/wheels/*.whl
    python3 scripts/release.py check-dist --version "$version" --index testpypi
    scripts/smoke-python.sh "$version" testpypi

Each smoke test creates a clean virtual environment. The index tests install
dependencies from PyPI and get only the exact Varmapack wheel from the
selected index. They check dependencies, version, the Randompack RNG,
Gamma times, OU and Slepian simulation and numerical results.

After TestPyPI passes and production publication is authorized, run

    python3 scripts/release.py check-dist --version "$version" --index testpypi &&
      "$tools" -m twine upload --repository pypi "$sdist" "$out"/wheels/*.whl
    python3 scripts/release.py check-dist --version "$version" --index pypi
    scripts/smoke-python.sh "$version" pypi

On resume, run the appropriate `--index` verification first. It compares
the local files to the saved manifest and then to the remote SHA-256
digests. For a partial upload, supply only the listed missing paths to
Twine and repeat verification. Stop on a conflicting digest or unexpected
file. Never replace the manifest or use `--skip-existing` to hide conflicts.

## R and CRAN

This channel can proceed while wheels build. Read the
[submission policy](https://cran.r-project.org/web/packages/policies.html#Submission)
and [CRAN checks and additional issues](https://cran.r-project.org/web/checks/check_results_varmapack.html).
Set `R_RELEASE` and `R_DEVEL` to the absolute executable paths and verify
both versions. Use current R-release or R-patched for the build.

    "$R_RELEASE" --version
    "$R_DEVEL" --version
    test -e "$tarball" || (cd "$out" && "$R_RELEASE" CMD build "$src/r-package")

For a new archive only, record its checksum once and save the manifest
in the shared handoff. On resume restore both files. Verify after every
transfer and before submission. Use `sha256sum` if `shasum` is unavailable.

    (cd "$out" && set -C && shasum -a 256 "varmapack_${version}.tar.gz" > R-SHA256SUMS)
    (cd "$out" && shasum -a 256 -c R-SHA256SUMS)
    (cd "$out" && "$R_DEVEL" CMD check --as-cran "$tarball")
    tar -xOf "$tarball" varmapack/DESCRIPTION | grep '^Packaged:'

Inspect `$out/varmapack.Rcheck/00check.log` and `00install.out`. Check
affected reverse dependencies with this candidate installed. For native
changes, also send this exact file to Windows R-devel on
[Win-Builder](https://win-builder.r-project.org/) when authorized.

    curl --fail --upload-file "$tarball" ftp://win-builder.r-project.org/R-devel/

Await the report emailed to the DESCRIPTION maintainer. Read `00check.log`
and ensure the result belongs to this archive. Compare the Windows binary's
DESCRIPTION `Packaged` field with the source value when a version has been
built more than once. A successful upload only queues a check. A pending
report holds up CRAN. Reassess all affected channels for shared-code defects.

Resolve errors, warnings and significant notes. If the archive changes,
repeat all checks and update the recorded checksum. On main update
`r-package/cran-comments.md` (excluded from the archive) with the version,
environments, results, explanations of notes, reverse dependencies and
any reason for a short release interval. Preserve links to the reports.

Upload the verified archive and concise comments via the
[CRAN form](https://cran.r-project.org/submit.html). Review the metadata,
submit and have the maintainer follow the private email confirmation link.
Monitor replies and the [package page](https://cran.r-project.org/package=varmapack).
Record confirmation and publication separately.

## Handoff

At each stopping point leave a dated update in a shared maintainer issue
or agreed release record. Store the checked files and logs in a durable
shared location, preserving paths relative to `$out`. Local `nogit/` and
`codex-plans/` are ignored and unavailable to the next clone. Keep private
email, confirmation links, tokens and credentials out of this record.

    Version, requested channels, owner and date
    Candidate SHA, Randompack versions, test hosts, results and log links
    PR, trial run, tag SHA, GitHub release and wheel run URLs
    Shared artifact location, Python SHA256SUMS and R tarball SHA-256
    TestPyPI and PyPI digest checks and clean-install results
    R checks, Win-Builder report, CRAN upload, confirmation and outcome
    Outstanding actions, blockers, owner and next safe command

## After each release

- Rerun status and verify requested publications, index digests, CRAN
  checks, and the [hosted documentation](https://varmapack.readthedocs.io/en/latest/).
  Record pending work and review links before closing the handoff.
- Review AGENTS.md, DEVELOPMENT.md, this guide and the release scripts.
  Capture reusable fixes and remove obsolete steps. Keep `MATRIX` and
  `PYTHONS` in `scripts/release.py`, the workflow, Python requirements
  and tests aligned when changing supported targets.
- Retain the original artifacts and results. Once the handoff is complete
  and the tagged checkout is clean, remove it with `git worktree remove "$src"`.
