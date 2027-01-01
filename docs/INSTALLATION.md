# Installation

You need a 64-bit Intel/AMD computer with Linux, or Windows with WSL2. No administrator rights are used and nothing of
your system is changed.

| Way | You need before | Commands |
|---|---|---|
| **1. Installer file** | nothing (a shell, `curl` or `wget`) | `sh install.sh` |
| **2. pip or pipx** | Python 3.10 or newer | `pipx install bulk-rnaseq-pipeline`, then `rnaseq-pipeline --setup` |
| **3. conda** | conda or mamba | one command (after acceptance by Bioconda) |

All three end with the same scientific programs, and with the same check:

```bash
rnaseq-pipeline --check
```

It sends a small real job through every program and through DESeq2. `HEALTH: PASS` or `WARNING` (for example no e-mail
address for NCBI) means that you can start; `FAIL` names the part and what to do.

`--setup` and `install.sh` exist from version 1.2.0 on. If `rnaseq-pipeline --version` shows an older version (PyPI can be behind
the newest tag on GitHub), use way 2 with the environment files (*Without --setup*, below).

**Windows:** open PowerShell as administrator once, run `wsl --install -d Ubuntu-24.04`, restart, open "Ubuntu" from
the start menu, and continue there as on Linux. Keep projects inside Linux (`~/rnaseq_projects`), not under `/mnt/c`.

## Requirements

* Linux x86_64. Tested on Ubuntu 22.04 and 24.04, including WSL2. macOS and Windows are not supported.
* Python 3.10 or newer (the test suite runs on 3.10, 3.11, 3.12 and 3.13).
* Disk: about 6 GB for the programs, plus data. Put projects on ext4/xfs. The tool refuses FAT32 (4 GB file limit) and
  warns about Windows drives mounted in WSL (`/mnt/c`), which are slow.
* RAM: 8 GB for mammalian genomes. Small genomes (yeast, bacteria) work with less.
* CPU: any x86-64. On processors without AVX2/BMI2 (roughly pre-2013, e.g. Xeon E5 v1/v2), the Bioconda
  StringTie 3.x builds cannot run. `--setup` and `--runtime-env tools` detect this and use StringTie 2.2.3 instead (a note says so). An environment created earlier with StringTie 3.x is detected by `rnaseq-pipeline --check`, which gives
  the one-line fix (`mamba install -n rnaseq-tools -c conda-forge -c bioconda "stringtie=2.2.3"`).
  The Bioconda recipe cannot do this adaptation (conda does not know which builds need AVX2); on such CPUs apply
  the same one-line fix after installing it.

## 1. Installer file

Download `install.sh`, `SHA256SUMS` and the `.whl` file of one release into one folder, then:

```bash
sh install.sh
```

It compares the program file with `SHA256SUMS`, brings its own Python, shows what will be installed, asks, and runs
the setup described below. Everything goes to `~/.rnaseq_pipeline`; the command becomes `~/.local/bin/rnaseq-pipeline`.
If the terminal says `command not found` afterwards, open a new terminal, or use the full path.

`sh install.sh --yes` does not ask, `--no-setup` leaves out the scientific programs, and `--package FILE.whl` names
another file. Running a newer `install.sh` upgrades; projects, references and settings are not touched.

## 2. pip or pipx

```bash
pipx install bulk-rnaseq-pipeline
rnaseq-pipeline --setup
rnaseq-pipeline --check
```

pip supplies only the Python part; FastQC, HISAT2, R and the others are not pip packages. If `pip install` answers
`externally-managed-environment`, use pipx, or a virtual environment
(`python3 -m venv ~/rnaseq && ~/rnaseq/bin/pip install bulk-rnaseq-pipeline`). Do not use `sudo` or
`--break-system-packages`.

### What `--setup` does

It downloads one small installer (micromamba, fixed version, checksum compared before it runs) and the exact packages
listed in the program, each with its SHA-256, into `~/.rnaseq_pipeline/runtime`. An existing conda installation, your
shell start-up files and system packages are not touched. The new installation is used only after it has passed its
checks; until then, and if anything fails, the one before stays in use.

| Command | Effect |
|---|---|
| `--setup` | show the plan, ask, install; if everything is there, only check |
| `--setup --dry-run` | show the plan only |
| `--setup --yes` | do not ask (for scripts) |
| `--setup --repair` | build a new installation in any case |
| `--setup --offline` | use only packages downloaded before |
| `--setup --extras all` | also the packages for GO and Reactome (larger, slower; not needed for the main results). The R packages are then chosen at installation time, not taken from the fixed list with checksums, and gene annotation comes from Bioconductor |
| `--remove-setup` | remove what `--setup` installed; projects, references and settings stay |

The same is in the program under **main menu → 4. Setup and repair**.

### Without `--setup` (your own conda; also for 1.1.2)

```bash
mamba env create -f "$(rnaseq-pipeline --runtime-env tools)"
mamba env create -f "$(rnaseq-pipeline --runtime-env r)"
```

The environments `rnaseq-tools` and `rnaseq-r` are found under `~/miniforge3`; for another place set
`environment.conda_root` in your settings (below).

## 3. conda (after release)

A Bioconda recipe is in `packaging/bioconda/bulk-rnaseq-pipeline/meta.yaml`. It puts the program and all scientific
programs into one environment:

```bash
mamba create -n rnaseq -c conda-forge -c bioconda --strict-channel-priority bulk-rnaseq-pipeline
mamba activate rnaseq
rnaseq-pipeline --check
```

**Status:** version 1.1.2 was submitted on 19 October 2026
([bioconda/bioconda-recipes#70436](https://github.com/bioconda/bioconda-recipes/pull/70436)). Look there whether it is
available. The recipe for 1.2.0 was built and tested from a local channel only. `--setup` is not needed with this way.

## From a source checkout (developers)

```bash
git clone https://github.com/vipin839/rnaseq_pipeline.git
cd rnaseq_pipeline
python3 -m pip install -e ".[dev]"      # in a virtual environment
```

`./rnaseq_pipeline` and `python3 rnaseq_pipeline.py` also run directly from the checkout; they need PyYAML.

## Upgrade, go back, remove

| | pipx | installer file |
|---|---|---|
| Upgrade | `pipx upgrade bulk-rnaseq-pipeline`, then `rnaseq-pipeline --setup` | run the new `install.sh` |
| Go back | `pipx install --force bulk-rnaseq-pipeline==1.1.2` | run the older `install.sh` |
| Remove | `rnaseq-pipeline --remove-setup`, then `pipx uninstall bulk-rnaseq-pipeline` | `rnaseq-pipeline --remove-setup`, then delete `~/.local/bin/rnaseq-pipeline` and `~/.rnaseq_pipeline` |

`install.sh` keeps the previous version until the next upgrade, so an analysis that is still running can finish. With pipx,
wait until no analysis is running before you upgrade.

Projects (`~/rnaseq_projects`) and references (`~/rnaseq_references`) are never removed. **Before you upgrade in the
middle of a study, copy the project folder.** An older version opens a project that 1.2.0 has continued, but it does not
understand the stricter records, calls the steps invalid and repeats them if you continue there.

### From 1.1.2 to 1.2.0

* Projects open as before. What 1.1.2 recorded about its files is weaker evidence; the program says so and checks the
  files completely when you continue. Steps whose records cannot
  prove their result are repeated; in the test (published 1.1.2, then 1.2.0) counts and statistics were identical afterwards.
* `rnaseq-pipeline --project DIR --migrate preview` shows what an update of the project file would add. `apply` keeps a
  copy, `undo` restores it.
* Local reads: you are asked once whether the libraries are bulk RNA-seq.

## Personal settings

Settings that belong to **you** rather than to a project — NCBI email and API key, where projects and references are
stored, the conda location — go in a user configuration file that is loaded automatically:

```bash
mkdir -p ~/.config/rnaseq-pipeline
cat > ~/.config/rnaseq-pipeline/config.yaml <<'EOF'
ncbi:
  email: "you@example.org"
  api_key: ""          # optional: raises NCBI's limit from 3 to 10 requests/second
projects_dir: ~/rnaseq_projects
reference_store: ~/rnaseq_references
EOF
chmod 600 ~/.config/rnaseq-pipeline/config.yaml
```

`--config FILE` adds another file on top, for example a lab profile. The API key and email are **never** copied into
projects, reports, manifests or logs.

## Where things are stored

| What | Default | Change with |
|---|---|---|
| Projects | `~/rnaseq_projects` | `projects_dir` or `--projects-dir` |
| Reference genomes and indexes (shared by all projects) | `~/rnaseq_references` | `reference_store` |
| User settings | `~/.config/rnaseq-pipeline/config.yaml` | `$XDG_CONFIG_HOME` |
| Programs installed by `--setup`, install logs, recent projects | `~/.rnaseq_pipeline` | `$RNASEQ_PIPELINE_HOME` |

The installed package directory is never written to.

## From 1.0.0

* Projects created with 1.0.0 keep working. Opening one removes any NCBI credentials that 1.0.0 had copied into its
  `config/project_config.yaml`.
* Existing checkpoints stay valid. Checkpoints written from 1.1.0 onwards also record the settings each stage
  depended on, so changing one later re-runs exactly the affected stages.
* On resume, the report stage of a finished 1.0.0 project is re-run once, because its manifest lacks the new input
  fingerprints and reference checksums. Nothing else is recomputed.
* The source layout moved from `python/rnaseq` to `src/rnaseq_pipeline`, and new projects default to
  `~/rnaseq_projects` instead of the program folder. Existing projects anywhere can still be opened with
  `--project DIR` or "Enter a project path".

## Tested versions

FastQC 0.12.1, MultiQC 1.35, fastp 1.3.7, HISAT2 2.2.3, samtools 1.24, StringTie 3.0.3 (the current release of the StringTie2
line), Subread/featureCounts 2.1.1, SRA Toolkit 3.4.1, RSeQC 5.0.5, R 4.5.3, DESeq2 1.50.2.
