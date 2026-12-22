# Releasing FRE-NCtools

These notes are for maintainers. You need write access to the
[repository](https://github.com/NOAA-GFDL/FRE-NCtools).

In short: merge a version change to `main`, wait for GitHub Actions to draft
the release, then review and publish the draft. Do not create the tag yourself.

## Version numbers

Versions look like `YYYY.NN` or `YYYY.NN.PP`:

* `YYYY.NN` is the year and the number of the release in that series, not the
  month. For example, `2024.05` came out in December 2024.
* `PP` is added for patch releases, starting at `01`. For example, `2026.01.03`
  is the third patch to `2026.01`.

Use two digits for `NN` and `PP`. The tag is the version number with no `v`
prefix.

Between releases, the version on `main` normally ends in `-dev`. For example,
`2026.01.03-dev` means "2026.01.03 plus later changes".

## Release steps

### 1. Check that `main` is ready

* Everything you want in the release is merged.
* The latest [CI run](https://github.com/NOAA-GFDL/FRE-NCtools/actions/workflows/main.yml?query=branch%3Amain)
  on `main` passed, including the "End-to-end distribution check" jobs.

### 2. Open a pull request that sets the version

Change the version in `AC_INIT` near the top of `configure.ac`, removing any
`-dev`:

```
AC_INIT(
  [FRE NCTools],
  [2026.01.04],
```

Keep the version on its own line in that form, because the release workflow
reads it from there. Do not change anything else in the pull request.

### 3. Merge it once CI passes

Merging a change to `configure.ac` starts the
[Draft release](https://github.com/NOAA-GFDL/FRE-NCtools/actions/workflows/tag.yaml)
workflow. It builds the package, runs `make distcheck`, and creates a draft
release with the source tarball attached.

Avoid merging anything else until the release is published.

### 4. Review the draft

When the workflow finishes, open the draft on the
[Releases](https://github.com/NOAA-GFDL/FRE-NCtools/releases) page. Only people
with write access can see it. Check that:

* the tag is the new version
* `fre-nctools-<version>.tar.gz` is attached
* the generated notes make sense; edit them to highlight important changes

### 5. Publish it

Select **Publish release**. GitHub creates the tag at this point, on the commit
the tarball was built from.

### 6. Merge the `-dev` pull request

Publishing starts a workflow that opens a pull request titled "Append dev to
version number post-release". CI does not run on it automatically, so close and
reopen it, then merge it once CI passes. The Draft release workflow runs again
after this merge, sees the `-dev` version and skips the release.

If you start another release before merging it, close it instead.

## If something goes wrong

**The Draft release workflow failed.** No tag or published release was created.
Build and test failures upload a `test-logs` artifact to the run.

* If the failure was temporary, re-run the failed jobs.
* If it needs a fix, merge the fix to `main`. Then open the workflow in the
  Actions tab and use **Run workflow** on `main`, unless the fix changed
  `configure.ac`, which starts the workflow by itself.

**The draft is wrong, or another change must go in.** Delete the draft, merge
the change, and run the workflow again as above.

**The workflow passed but there is no draft.** The version ends in `-dev` or is
already published. The "Read version" step says which.

**The tag already exists, but there is no release.** Publishing uses the
existing tag and does not move it. Before publishing, check that the tag points
to the commit the tarball was built from.

**A published release has a bug.** Do not move the tag or replace the tarball.
Fix the bug and make a new patch release.
