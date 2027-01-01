# Release procedure

The version is defined in exactly one place, `src/rnaseq_pipeline/__init__.py` (`__version__`). `pyproject.toml` reads
it, and `tests/unit/test_release.py` fails if the CHANGELOG top entry or the Bioconda recipe disagree.

## Release 1.2.0 (1 January 2027)

What was tested, and where, is in docs/verification_results.md. The tag `v1.2.0` marks the source; the GitHub release, PyPI and
Bioconda are separate steps, done only on the owner's request. Before they are done:

1. CI must be green on the released commit. It is the only test on Ubuntu 22.04 and on Linux outside WSL2: every test, none
   skipped, on Ubuntu 22.04 with Python 3.10 and on Ubuntu 24.04 with Python 3.13, and the fast tests on all versions between.
   Done on 1 January 2027 (commit 93e3d9c): 13 jobs green, 723 of 723 tests in both complete ones.
2. The recipe has no checksum on purpose (`sha256: none-yet…`): it can only be made from the published tag (step 5).
3. Publish `install.sh`, `SHA256SUMS` and the wheel **together** as files of the GitHub release:
   `cp packaging/bootstrap/install.sh dist/ && (cd dist && sha256sum *.whl *.tar.gz install.sh > SHA256SUMS)`.
   Then test it from a new user account with the files downloaded from the release page. Only after that write the download command
   into docs/INSTALLATION.md; no address is given there now, because there is none yet.
4. Tell users of 1.1.2 about the exchanged-reads defect (first entry in CHANGELOG.md, 1.2.0).

If a release turns out to be broken: do not replace its files. Yank it on PyPI (it stays installable by exact version), publish a
corrected version, and tell users how to go back (docs/INSTALLATION.md, "Upgrade, go back, remove").

## Release 1.1.2 (19 October 2026)

Packaging release: the distribution is renamed `bulk-rnaseq-pipeline` (PyPI refuses `rnaseq-pipeline` as too similar
to the existing `rnaseqpipeline`), and PyPI publishing runs through Trusted Publishing (`publish.yml`).
Published to PyPI on 19 October 2026 (https://pypi.org/project/bulk-rnaseq-pipeline/, with attestations); verified
with `pipx install bulk-rnaseq-pipeline` in a clean HOME (`--version` 1.1.2, `--check`: 0 failed). Bioconda:
bioconda/bioconda-recipes#70436, all checks green, awaiting review.

## Release 1.1.1 (19 October 2026)

Bug-fix release: FastQC pinned below 0.13 (0.13 dropped `--noextract`; fresh 1.1.0 installs failed at raw-read QC),
and the health check uses the QC step's FastQC options. Verified locally (lint, 274 tests: 266 by default + 8 packaging,
`twine check`, `--check` with FastQC 0.12.1 → no failures and with FastQC 0.13.0 → FAIL) and in CI (11 jobs). Tag
`v1.1.1` and GitHub release with sdist + wheel. PyPI and Bioconda: still only on the owner's request.

## Release readiness of 1.1.0 (P3, 25 September 2026)

| Item | Status |
|---|---|
| Core stabilization (P0, P1) and real-data acceptance (P2: Arabidopsis full data; human GRCh38) | done — see docs/TESTING.md |
| Test suite | 273 tests pass (265 by default + 8 packaging) |
| CI | 11 jobs green on Node 24 actions (checkout v7, setup-python v7, upload-artifact v7, setup-micromamba v3); no warnings |
| Clean install from GitHub (`pipx install git+…`, empty HOME, minimal PATH) | verified: commands on PATH, version 1.1.0, runtime environment files found (CPU-aware), clear errors |
| Bioconda recipe | run dependencies equal the tested environment files (enforced by `test_release.py`); dependencies solve in one environment with the tested versions; `bioconda-utils lint`: All checks OK |
| Tag `v1.1.0` and GitHub release (sdist + wheel attached) | done, 25 September 2026 (step 3 below) |
| PyPI, Bioconda submission | **not done — only on the owner's request** (steps 4–5 below) |

## 1. Prepare

1. Set `__version__` (semantic versioning: MAJOR incompatible, MINOR features, PATCH fixes).
2. Add the `## X.Y.Z — YYYY-MM-DD` entry at the top of `CHANGELOG.md`. Describe behaviour changes as
   old → new → reason → consequence.
3. Update `{% set version = "X.Y.Z" %}` in `packaging/bioconda/bulk-rnaseq-pipeline/meta.yaml` and reset `build: number` to 0.
4. New versions of the scientific programs: change `src/rnaseq_pipeline/envs/*.yml`, then run
   `packaging/update_locks.sh /path/to/micromamba`, and all tests below. The lock files are what `--setup` installs.
5. Update `CITATION.cff`, and `docs/verification_results.*` from the final test run (docs/TESTING.md).

## 2. Verify locally (all must pass)

```bash
ruff check src tests benchmarks packaging
pytest tests                                       # with the scientific tools available; faster: docs/TESTING.md
RNASEQ_PACKAGING_TESTS=1 pytest tests/packaging
rm -rf dist && python -m build && twine check dist/*
rnaseq-pipeline --check                            # HEALTH: PASS or WARNING, never FAIL
packaging/acceptance.sh COMMAND NEW_FOLDER dist/*.whl     # for a copy installed with pip, with install.sh and with conda
python benchmarks/fault_study.py NEW_FOLDER               # "false acceptance" and "false alarm" must be 0
```

Then run the synthetic truth dataset through the CLI and compare it with the previous release (see docs/TESTING.md):
the count matrix and DESeq2 results must be identical, unless a documented change explains the difference.

## 3. Tag and publish the source

```bash
git commit -am "Release X.Y.Z"
git tag -a vX.Y.Z -m "rnaseq-pipeline X.Y.Z"
git push origin main vX.Y.Z
```

CI (`.github/workflows/ci.yml`) runs lint, unit/security/failure tests on Ubuntu 22.04 and 24.04 × Python 3.10–3.13,
packaging tests, and the full integration suite with the real tools. Do not continue unless it is green.

Create the GitHub release from the tag and attach `dist/*` (sdist and wheel).

## 4. PyPI (automatic, Trusted Publishing)

Publishing the GitHub release starts `.github/workflows/publish.yml`, which downloads the release's sdist and wheel,
checks their names and version against the tag, runs `twine check --strict` and uploads them to PyPI as
`bulk-rnaseq-pipeline`. PyPI trusts exactly this workflow (owner `vipin839`, repository `rnaseq_pipeline`, workflow
`publish.yml`, environment `pypi`); no token exists. To retry: Actions → "Publish to PyPI" → Run workflow → the tag.

Verify in a clean shell: `pipx install bulk-rnaseq-pipeline && rnaseq-pipeline --version`.

## 5. Bioconda

1. Fill the source checksum from the published tag:
   `packaging/bioconda/update_sha256.sh`
2. Fork https://github.com/bioconda/bioconda-recipes, copy `packaging/bioconda/bulk-rnaseq-pipeline/` to
   `recipes/bulk-rnaseq-pipeline/`, commit on a branch.
3. Check locally (bioconda-utils environment: `mamba create -n bioconda-utils -c conda-forge -c bioconda bioconda-utils`):
   ```bash
   bioconda-utils lint recipes config.yml --packages bulk-rnaseq-pipeline
   bioconda-utils build recipes config.yml --packages bulk-rnaseq-pipeline          # add --docker --mulled-build-and-test if Docker is available
   ```
4. Open the pull request. Bioconda CI builds the package and runs the recipe tests, including
   `rnaseq-pipeline --check`, which runs HISAT2, samtools, featureCounts, StringTie, fastp, FastQC and DESeq2 on a tiny job.
5. After it is merged: `mamba create -n rnaseq -c conda-forge -c bioconda bulk-rnaseq-pipeline`.

Later versions are usually picked up by the Bioconda autobump bot from new GitHub tags.

## 6. After publishing

Install with each published method in a clean environment and run `rnaseq-pipeline --check`. Only then list the
method as available in README.md and docs/INSTALLATION.md.
