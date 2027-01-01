# Bulk RNA-seq Pipeline (`rnaseq-pipeline`)

An interactive, terminal-based pipeline for **bulk** RNA-seq: from public accessions (SRA, GEO, ENA) or local FASTQ files
to differential-expression results, plots and an HTML report.

* **Python** does everything up to the gene count matrix: download/import, FASTQ validation, FastQC/MultiQC, the quality gate,
  fastp, reference preparation, HISAT2, BAM validation and QC, strandedness, StringTie2 and featureCounts.
* **R** runs DESeq2 and everything after it: normalisation, tests, up/down genes, and plots.
* Every step **checks its results independently** (for example, FASTQ reads = HISAT2 reads = BAM primary records;
  count-matrix column sums = featureCounts assigned reads; up/down tables derived again from the full table).
* **Interrupted work continues.** A result is used again only if the complete content of its input, output and settings
  is still the same (SHA-256); otherwise exactly the affected steps are repeated.
* Decisions about the science (trimming, strandedness, groups) are **never guessed**; you confirm each one, with
  an explanation.
* Works on your computer: no cloud, no account, no telemetry.

> **New to RNA-seq or to this tool?** Read the illustrated **User Guide and Learning Book**
> ([PDF](docs/RNAseq_Pipeline_User_Guide.pdf) · [Word](docs/RNAseq_Pipeline_User_Guide.docx)): installation step by
> step, every stage and tool explained in plain language with flowcharts, how to read the results and plots, a worked
> example, troubleshooting, a glossary and how to cite. No programming knowledge needed. The book was written for 1.1.2;
> its first page lists what differs in 1.2.0.

```
DATA (SRA / GEO / ENA / local, or search NCBI) -> FASTQ validation -> FastQC + MultiQC -> quality gate
  -> [fastp -> validation -> FastQC + MultiQC]  (only if you decide to trim)
  -> reference (catalog, any organism from NCBI, or your own FASTA + GTF; validated; HISAT2 index)
  -> HISAT2 | samtools sort -> BAM validation -> BAM QC -> strandedness (inferred, confirmed)
  -> StringTie2 (transcript TPM)   and   featureCounts (gene counts)      <- independent
  -> count matrix -> experimental design (you confirm) -> DESeq2 -> plots -> validated HTML report + manifest
```

## Install

Linux (64-bit Intel/AMD) or Windows with WSL2; no administrator rights; about 6 GB.

```bash
pipx install bulk-rnaseq-pipeline      # the program (needs Python 3.10 or newer)
rnaseq-pipeline --setup                # FastQC, HISAT2, R, DESeq2 ... for your user only (from version 1.2.0)
rnaseq-pipeline --check                # a small real job through every program
```

Without Python: the installer file of a release (`sh install.sh`). With conda: the Bioconda package, once accepted.
If `rnaseq-pipeline --version` shows 1.1.2 or older, `--setup` does not exist yet; for that case, and for all details, upgrading
and removing, see [docs/INSTALLATION.md](docs/INSTALLATION.md).

## Use

```bash
rnaseq-pipeline                                              # menu
rnaseq-pipeline --project ~/rnaseq_projects/RNAseq_MyStudy   # open a project
rnaseq-pipeline --validate-project DIR                       # check a project: PROJECT HEALTH PASS / WARNING / FAIL
rnaseq-pipeline --project DIR --export results.zip           # a bundle to share, without folder names, keys, e-mail addresses
rnaseq-pipeline --dry-run --project DIR                      # show what would run
```

Other programs can use it through JSON files: [docs/HEADLESS_CONTRACT.md](docs/HEADLESS_CONTRACT.md).

## What is supported

| | Status | Notes |
|---|---|---|
| Bulk RNA-seq, paired-end or single-end, Illumina | **Supported** | the layout must be the same for all samples in a project |
| Unstranded / forward / reverse libraries | **Supported** | inferred with RSeQC and confirmed; all three tested end to end |
| Human, mouse, yeast and plants (catalogue of 27 references); any organism with an NCBI GTF; custom FASTA + GTF | **Supported** | genome and annotation compatibility is checked (names, lengths, assembly) |
| Bacteria (CDS-only NCBI annotation) | **Supported** | counts CDS; StringTie2 skipped; tested with E. coli UTI89 |
| Designs `~ condition`, `~ batch + condition`, several groups/contrasts | **Supported** | ≥2 biological replicates per group; confounding refused |
| Lanes / technical replicates | **Supported** | summed on request |
| Time course (LRT), interactions, continuous covariates | **Not supported** | planned |
| Mixed layouts or organisms in one project | **Refused** | use separate projects |
| Single-cell RNA-seq (10x, Drop-seq, Smart-seq, …) | **Refused** | recognised from metadata and read structure where possible; if nothing describes the library, you are asked. Use Cell Ranger / STARsolo / alevin-fry |
| Human-scale data on a small machine | **Partially** | the index is built without splice sites below ~160 GB RAM (sites are given at alignment); ~8 GB RAM needed to align (estimates; not measured with this version) |
| GO / Reactome enrichment | **Partially** | optional; needs extra R packages; not part of the tested core |
| macOS, Windows (native) | **Not supported** | Linux and WSL2 only |
| Web interface, HPC schedulers, containers | **Not supported** | future versions |

## Documentation

| Document | Contents |
|---|---|
| [User Guide and Learning Book (PDF)](docs/RNAseq_Pipeline_User_Guide.pdf) / [Word](docs/RNAseq_Pipeline_User_Guide.docx) | complete illustrated guide for users: setup, workflow with flowcharts, every tool, result interpretation, worked example, troubleshooting, glossary, citation |
| [docs/INSTALLATION.md](docs/INSTALLATION.md) | install options, runtime layer, user settings, upgrading |
| [docs/USER_GUIDE.md](docs/USER_GUIDE.md) | step-by-step use, menus, decisions, resuming, logs |
| [docs/PIPELINE_METHODS.md](docs/PIPELINE_METHODS.md) | what each stage does, parameters, thresholds, validation |
| [docs/verification_results.md](docs/verification_results.md) | every step × every kind of failure, with the outcome of the last test run |
| [docs/VERIFICATION_MATRIX.md](docs/VERIFICATION_MATRIX.md) | earlier findings: requirement → code → tests → evidence → status |
| [docs/EVALUATION_PLAN.md](docs/EVALUATION_PLAN.md) | what was measured, what is only planned |
| [docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md) | checklist for a publication |
| [docs/TESTING.md](docs/TESTING.md) | test suites, synthetic truth data, real-data evidence |
| [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md) | errors and fixes |
| [docs/DEVELOPER_GUIDE.md](docs/DEVELOPER_GUIDE.md) | architecture and extension points |
| [docs/RELEASE.md](docs/RELEASE.md) | release procedure (tag, PyPI, Bioconda) |
| [CHANGELOG.md](CHANGELOG.md) | version history |

## How to cite

> Vipin (2026). rnaseq-pipeline: an interactive, validated and resumable bulk RNA-seq pipeline (version X.Y.Z)
> [Computer software]. GitHub. https://github.com/vipin839/rnaseq_pipeline

Please also cite the tools the pipeline runs (FastQC, MultiQC, fastp, HISAT2, SAMtools, RSeQC, StringTie2,
featureCounts, DESeq2, apeglm). Full references and an example methods paragraph are in chapter 22 of the
[User Guide](docs/RNAseq_Pipeline_User_Guide.pdf).

Write the version you used (`rnaseq-pipeline --version`); [CITATION.cff](CITATION.cff) holds the same data. There is no DOI yet.

## Developer and contact

Developed and maintained by **Vipin** ([github.com/vipin839](https://github.com/vipin839/)).

* Website: [www.vipin.social](https://www.vipin.social/)
* E-mail: [sainivipin839@gmail.com](mailto:sainivipin839@gmail.com)
* Questions and bug reports: [GitHub issues](https://github.com/vipin839/rnaseq_pipeline/issues)

License: MIT.
