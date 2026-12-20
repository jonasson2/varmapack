# Releasing Varmapack

Run release commands from current main and build archives from the verified
tag. Publish only to requested channels. GitHub covers C and MATLAB,
TestPyPI and PyPI cover Python, and CRAN covers R.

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

Find the [handoff](#handoff) in the designated private record or project
issues. Check the remote, local changes, tags, drafts, runs and open PRs.

    git remote -v
    gh auth status &&
    gh issue list -R "$repo" --state all --search "in:title Release $tag" &&
    git fetch "$upstream" main --tags &&
    scripts/release-status.sh --version "$version" &&
    git ls-remote --tags "$upstream" "refs/tags/$tag" "refs/tags/$tag^{}" &&
    gh release list -R "$repo" --limit 20

Stop on a failed check or unknown result. Status is read-only. Restore any
shared candidate files in `$out`. Compare existing local and remote tag
commits with the tested SHA in the handoff. Resolve discrepancies first.
Check maintainer mail and [CRAN incoming](https://cran.r-project.org/incoming/)
before uploading. Registries can lag behind submissions.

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

Start a new version on clean main. Check Randompack minimums in the root
build, `python/pyproject.toml` and `r-package/DESCRIPTION` against the APIs
used. Record the published releases you tested.

    git pull --ff-only "$upstream" main &&
    changes=$(git status --porcelain) && test -z "$changes" &&
    pkg-config --modversion randompack &&
    uv pip show randompack &&
    Rscript --vanilla -e 'packageVersion("randompack")' &&
    scripts/set_version.sh "$version"

The setter updates both Meson files, the public header, Python metadata
and lock entry, R DESCRIPTION and VERSION, then syncs both packages.
If interrupted, inspect the diff, fix the cause and repeat just the setter.
It accepts the old and requested versions. Investigate any third version.

Move the unreleased notes under exactly `## X.Y.Z` in `CHANGELOG.md` and
update `r-package/NEWS.md`. If Python dependencies changed, run
`uv lock --directory python` and review the resolution. Regenerate
documentation and reinstall the editable package.

    scripts/generate-readme.sh &&
    Rscript --vanilla -e 'devtools::document("r-package")' &&
    Rscript --vanilla -e 'devtools::build_readme("r-package")' &&
    meson setup build --reconfigure --buildtype=release &&
    uv pip install -e python --no-build-isolation &&
    scripts/test-all.sh -q &&
    git diff --check &&
    git status --short

Review all changes, commit the candidate and repeat setup in a clean checkout.

    scripts/test-all.sh -c &&
    changes=$(git status --porcelain) && test -z "$changes" &&
    commit=$(git rev-parse HEAD)

For [separate MATLAB testing](DEVELOPMENT.md#fresh-checkout), use
`-c --no-matlab` above and `--matlab-only` on the MATLAB host. Record both
passes at the same clean SHA before proceeding. Run changed documentation
examples. Push the tested commit through normal review. If merging changes
the SHA, rerun the checks on the resulting commit.

## GitHub

Set `commit` to the full tested SHA from the handoff. Skip dispatch if a
passing trial is already recorded for that SHA.

    git fetch "$upstream" main &&
    head=$(git rev-parse HEAD) && test "$head" = "$commit" &&
    main=$(git rev-parse FETCH_HEAD) && test "$main" = "$commit" &&
    candidate=$(git show "$commit:VERSION") && test "$candidate" = "$version" &&
    gh workflow run python-wheels.yml -R "$repo" --ref main -f build='cp313-*' &&
    gh run list -R "$repo" --workflow python-wheels.yml --branch main --commit "$commit"

Wait for completion. Check the selector and run link. The CPython 3.14-only
Linux ARM64 job may produce no wheels in this trial. All six jobs must pass.

    python3 scripts/release.py check-trial &&
    notes=$(git show "$commit:CHANGELOG.md") &&
    printf '%s\n' "$notes" | awk -v h="## $version" '
      /^## / {show = ($0 == h); next} show' > "$out/notes.md" &&
    grep -q '[^[:space:]]' "$out/notes.md" &&
    cat "$out/notes.md"

Review the notes. Retest and repeat the trial after any fixes.
For a completed trial on an older SHA, replace the first command above with
`gh run view RUN_ID -R "$repo" --json headSha,headBranch,event,jobs,conclusion`
and check that the commit remains on main with
`git merge-base --is-ancestor "$commit" FETCH_HEAD`.

Skip tag creation or push if already done. Always check both tag commits
against the tested SHA before publishing. Never move a tag.

    git tag -a "$tag" "$commit" -m "Varmapack $version" &&
    tagged=$(git rev-parse "refs/tags/$tag^{commit}") && test "$tagged" = "$commit" &&
    git push --no-follow-tags "$upstream" "refs/tags/$tag" &&
    remote=$(gh api "repos/$repo/commits/refs/tags/$tag" --jq .sha) &&
    test "$remote" = "$commit" &&
    gh release create "$tag" -R "$repo" --verify-tag \
      --title "Varmapack $version" --notes-file "$out/notes.md"

For a reviewed draft replace only the last command with
`gh release edit "$tag" -R "$repo" --draft=false --verify-tag`.
Publishing the release starts the [wheel workflow](.github/workflows/python-wheels.yml).
Pushing a tag alone does not start it. Publish to PyPI manually.
Use a new version for fixes after publication.

## Tagged source

Set `commit` to the full tested SHA from the handoff. Skip the first line
if the worktree exists. Run all checks from main.

    git worktree add --detach "$src" "refs/tags/$tag" &&
    tagged=$(git rev-parse "refs/tags/$tag^{commit}") && test "$tagged" = "$commit" &&
    head=$(git -C "$src" rev-parse HEAD) && test "$head" = "$commit" &&
    candidate=$(cat "$src/VERSION") && test "$candidate" = "$version" &&
    changes=$(git -C "$src" status --porcelain) && test -z "$changes"

The channels below can proceed independently. **Before the first upload
for each channel**, save and verify the checked files and manifest in
shared storage and record their location in the [handoff](#handoff).

## Python wheels and PyPI

Inspect the latest run and all jobs. Release artifacts expire after seven days.

    gh run list -R "$repo" --workflow python-wheels.yml --branch "$tag" \
      --commit "$(git -C "$src" rev-parse HEAD)"

Inspect failures with `gh run view RUN_ID -R "$repo" --log-failed`. Retry
transient failures with `gh run rerun RUN_ID -R "$repo" --failed`. If artifacts
expired before collection, run `scripts/wheel-build.sh --version "$version"`
on main, wait for the tagged build and add `--manual` to the download below.

Run only missing steps. If a manifest exists, restore the original files
and skip to verification. Rebuilding may change the bytes.

    scripts/wheel-download.sh --version "$version" &&
    (test -e "$sdist" || "$tools" -m build --sdist --outdir "$out" "$src/python") &&
    "$tools" -m twine check --strict "$sdist" "$out"/wheels/*.whl &&
    scripts/smoke-python.sh "$version" sdist &&
    python3 scripts/release.py check-dist --version "$version" --record

The downloader checks the event, tag, SHA, six jobs and 25 wheels for
CPython 3.10–3.14 on Linux and macOS (x86_64 and ARM64) and Windows AMD64.
Linux ARM64 builds 3.14 separately. Preserve the sdist, `wheels/` and
`SHA256SUMS` together.

After saving the shared copy, upload to TestPyPI using its explicit URL.

    python3 scripts/release.py check-dist --version "$version" &&
    "$tools" -m twine upload --repository-url https://test.pypi.org/legacy/ \
      "$sdist" "$out"/wheels/*.whl

Wait for TestPyPI to update. For a TestPyPI-only release, finish with
digest verification and a clean install.

    python3 scripts/release.py check-dist --version "$version" --index testpypi &&
    scripts/smoke-python.sh "$version" testpypi

For an authorized production release, run the same checks before uploading.
Smoke tests get dependencies from PyPI and Varmapack from the selected index.

    python3 scripts/release.py check-dist --version "$version" --index testpypi &&
    scripts/smoke-python.sh "$version" testpypi &&
    "$tools" -m twine upload --repository-url https://upload.pypi.org/legacy/ \
      "$sdist" "$out"/wheels/*.whl

Once PyPI has updated, verify publication.

    python3 scripts/release.py check-dist --version "$version" --index pypi &&
    scripts/smoke-python.sh "$version" pypi

On resume check the target with `--index` first. For a partial upload,
replace the file arguments in that upload command with only the listed
missing paths and repeat verification. Stop on unexpected files or digest
conflicts. Never replace the manifest or use `--skip-existing`.

## R and CRAN

Read the [submission policy](https://cran.r-project.org/web/packages/policies.html#Submission)
and [CRAN checks and additional issues](https://cran.r-project.org/web/checks/check_results_varmapack.html).
Set `R_RELEASE` and `R_DEVEL` to the absolute executable paths and verify
both versions. Use current R-release or R-patched for the build.

    "$R_RELEASE" --version &&
    "$R_DEVEL" --version

For a new archive only, build and record its checksum once. On resume
restore the exact archive and `R-SHA256SUMS` together.

    (test -e "$tarball" || (cd "$out" && "$R_RELEASE" CMD build "$src/r-package")) &&
    python3 scripts/release.py check-r --version "$version" --record

Verify after every transfer and before submission. Check with R-devel.

    python3 scripts/release.py check-r --version "$version" &&
    (cd "$out" && "$R_DEVEL" CMD check --as-cran "$tarball") &&
    tar -xOf "$tarball" varmapack/DESCRIPTION | grep '^Packaged:'

Inspect `$out/varmapack.Rcheck/00check.log` and `00install.out`. Check
affected reverse dependencies with this candidate installed. For native
changes, have the DESCRIPTION maintainer send the shared archive to
Windows R-devel on [Win-Builder](https://win-builder.r-project.org/) when authorized.

    python3 scripts/release.py check-r --version "$version" &&
    curl --fail --upload-file "$tarball" ftp://win-builder.r-project.org/R-devel/

Wait for the emailed report before CRAN submission. Save it promptly and
read `00check.log`. For repeated builds of one version, match the Windows
binary's DESCRIPTION `Packaged` field to the source. Reassess all affected
channels for shared-code defects.

Resolve errors, warnings and significant notes. If the archive changes,
retain the old candidate and repeat all checks on the new one. On main update
`r-package/cran-comments.md` (excluded from the archive) with the version,
environments, results, explanations of notes, reverse dependencies and
any reason for a short release interval. Preserve links to the reports.

Recheck the checksum with `check-r` and upload the archive and comments via
the [CRAN form](https://cran.r-project.org/submit.html). If submitting on
the maintainer's behalf, explain why in the comments. Review the metadata and submit.
The DESCRIPTION maintainer must follow the private email confirmation link.
Monitor replies and the [package page](https://cran.r-project.org/package=varmapack).
Record confirmation and publication separately.

## Handoff

Use one `Release vX.Y.Z` issue or agreed private record. Update it before
uploads and at each stopping point. Preserve paths relative to `$out` in
durable shared storage. Local `nogit/` and `codex-plans/` are ignored.
Keep private mail, confirmation links and credentials out of the record.

    Version, requested channels, owner and date
    Candidate SHA, Randompack versions, test hosts, results and log links
    PR, trial run, tag SHA, GitHub release and wheel run URLs
    Shared artifact location, Python SHA256SUMS and R tarball SHA-256
    TestPyPI and PyPI digest checks and clean-install results
    R checks, Win-Builder report, CRAN upload, confirmation and outcome
    Outstanding actions, blockers, owner and next safe command

## After each release

- Rerun status and verify requested publications, index digests and CRAN checks.
- In [Read the Docs builds](https://app.readthedocs.org/projects/varmapack/builds/),
  verify [stable](https://varmapack.readthedocs.io/en/stable/) passed at the
  tagged SHA and [latest](https://varmapack.readthedocs.io/en/latest/) at
  upstream main. Record both build links and any pending work.
- Review AGENTS.md, DEVELOPMENT.md, this guide and the scripts. Document
  reusable fixes and remove obsolete steps. Keep `MATRIX` and `PYTHONS` in
  `scripts/release.py` aligned with the workflow, Python requirements and tests.
- Retain the original artifacts and results. Once the handoff is complete
  and the tagged checkout is clean, remove it with `git worktree remove "$src"`.
