# User Guide

> This page is the short reference. For the full illustrated guide (installation, every step and tool explained with
> flowcharts, result interpretation, worked example, glossary and citation), see the
> **User Guide and Learning Book**: [PDF](RNAseq_Pipeline_User_Guide.pdf) · [Word](RNAseq_Pipeline_User_Guide.docx).

## Starting

```bash
rnaseq-pipeline            # after installation (docs/INSTALLATION.md)
./rnaseq_pipeline          # or directly from a source checkout
```

| Option | Meaning |
|---|---|
| `--project DIR` | open a project directly (goes to the project menu) |
| `--dry-run` | check tools, paths, reference, inputs and disk; print the commands; execute nothing |
| `--auto` | skip the menu for quick stages; decisions and expensive steps still ask |
| `--config FILE` | YAML file whose values override the defaults and your user configuration (for example a lab profile) |
| `--projects-dir DIR` | where projects are listed and created (default `~/rnaseq_projects`, or `projects_dir` in your user configuration) |
| `--verbose` | also print every command and debug message on screen |
| `--setup` | install, check or repair the scientific programs (docs/INSTALLATION.md) |
| `--export FILE.zip` | with `--project`: a bundle to share (`--export-kind results`, the default) or to archive (`project`); `--verify-export FILE` checks one |
| `--relink OLD NEW` | with `--project`: reads or references outside the project were moved |
| `--sensitivity` | with `--project`: repeat the finished test without each sample in turn |
| `--check` | health check: system, configuration, tools, a real mini-job through every tool and DESeq2, network. Prints `HEALTH: PASS / WARNING / FAIL`; exit code 1 only on FAIL |
| `--quick` | with `--check`: skip the functional mini-job and network tests |
| `--validate-project DIR` | re-verify a project without menus; prints `PROJECT HEALTH: PASS / WARNING / FAIL`; exit code 1 on FAIL |
| `--runtime-env tools\|r` | print the path of the shipped conda environment file (for `mamba env create -f`) |
| `--version` | print the version |

Your personal settings (NCBI email and API key, `projects_dir`, `reference_store`) belong in
`~/.config/rnaseq-pipeline/config.yaml`, which is loaded automatically; see docs/INSTALLATION.md. They are never copied
into projects, reports, manifests or logs.

Status tags: `[INFO]` information, `[OK]` validated success, `[RUNNING]` in progress, `[WARNING]` needs your attention
but not fatal, `[ERROR]`/`[FAILED]` stopped, `[SKIPPED]` not needed (already valid, or not requested), `[ACTION]` a recommendation.

## A new project, step by step

1. **System check.** OS, CPU, RAM, disk, filesystem, Python, R, conda. Critical problems (for example a FAT32 disk
   or a read-only location) stop here.
2. **Project name.** Letters, digits, `.`, `_` and `-` only. A folder `RNAseq_<name>` is created.
3. **Data input**
   * *Sample sheet* and *Write an empty sample sheet to fill in*: one line per sample with its files and
     groups. Every problem is named with its line. Groups from the table are proposed later; you still confirm them.
   * *Search NCBI for a dataset* (no accession needed): search **GEO series** or **SRA runs** by keywords and
     by field, e.g. organism, strategy, platform, date. Option *Show searchable fields (indexes)* lists the
     indexes of a database (from NCBI `einfo`) so you can see exactly what can be filtered on. Results are
     shown page by page with organism, sample count and title; pick one and its runs are loaded into the project.
     NCBI asks callers to identify themselves: set `ncbi.email` in the configuration, and optionally a free
     `ncbi.api_key` (raises the rate limit from 3 to 10 requests/second).
   * *NCBI SRA*: run, experiment, study or BioProject accessions. Downloaded with `prefetch`, checked with
     `vdb-validate`, and converted with `fasterq-dump`.
   * *NCBI GEO*: a series (GSE). Samples are linked to SRA runs, and GEO sample characteristics are shown to help you.
   * *ENA*: any ENA/SRA accession. FASTQ files are downloaded directly and their MD5 checksums verified.
   * *Local FASTQ*: files or directories. Pairs are detected from `_R1/_R2`, `_1/_2` or Illumina `_R1_001` names.
     Files are **symlinked** by default, so nothing is duplicated and the originals are never modified.
   * If nothing describes the libraries (usual for local files), you are asked once whether they are **bulk** RNA-seq.
     Single-cell reads can look the same, so the program does not guess.
   * The metadata table (organism, layout, instrument, reads, size, description) is shown for you to review.
     You then choose **Full data**, or a **Pilot subset** (the first N reads of each run) for testing only.
     Pilot runs carry a warning in the report and the manifest.
4. **Reference.** Choose the organism and source (GENCODE, Ensembl, RefSeq, UCSC, a custom local FASTA + GTF,
   or an existing prepared reference or index). For anything outside the catalog choose
   **Search NCBI for ANY organism**: type a species, strain or taxid (it pre-fills the organism found in your
   data), pick an assembly from the results, and the genome + GTF are downloaded from NCBI and MD5-verified. The download URLs and sizes are shown. Nothing is downloaded until
   the *Reference preparation* step, where you confirm again.
5. **Optional databases.** GO/Reactome enrichment, off by default.
6. **Samples.** Use all samples, or a subset (useful for debugging).

The pipeline then walks through the stages. Each stage shows a screen like this:

```
STEP 7 — ALIGNMENT (HISAT2)
Samples: 6   Validated: 6/6   Reference: GRCh38 / GENCODE 46   Threads: 11   Estimated storage: 40.3 GB
1. Start alignment  2. Review settings  3. Change settings  4. Validate inputs again  5. Return to main menu  6. Cancel
```

### Decisions you will be asked to make

* **Quality gate.** The assessment is PASS / REVIEW / TRIMMING RECOMMENDED / FAIL per sample, with reasons. You choose:
  accept the recommendation, run fastp, skip trimming, **review the evidence per sample** (metrics next to their
  thresholds, which findings are technical problems and which are normal for RNA-seq, and where the reports are;
  then back to the same choice), or stop.
* **Strandedness.** RSeQC evidence is shown per sample. You confirm the inferred value or choose one. If it cannot be
  determined you **must** choose. It is never guessed silently.
* **Technical replicates.** If several runs belong to one biological sample (lanes), you are asked whether to sum them.
* **Experimental design.** Nothing is assumed. You assign a condition to every sample, either one by one, by text pattern,
  from a TSV file, or by explicitly picking a public metadata field. You can add covariates (batch, sex, ...),
  set the formula (`~ condition` or `~ batch + condition`), the reference (baseline) level and the contrasts. The
  design is validated (replicates, confounding, valid names) and must be **confirmed** before DESeq2.
* **Proceed to DESeq2?** A transition record is shown first.

## The project page

**Main menu → 2. Resume a project** (or `rnaseq-pipeline --project DIR`) opens the page of a project. It shows what is
done, what is missing, what needs attention, and the next step. States of a step:

| State | Meaning |
|---|---|
| verified | finished, and the files are still the ones that were checked |
| skipped | not needed because of a decision (for example no trimming) |
| warning | finished; something should be looked at |
| waiting | a decision of yours is needed |
| pending | not done yet |
| stale | something it depends on has changed; it will be repeated |
| failed / interrupted | nothing of it is used; it will be repeated |

| Entry | Use it to |
|---|---|
| 1 Continue | run what is missing; before it starts, the steps to be repeated are listed |
| 2 Run one step again | repeat a step although it is valid |
| 3, 4 Samples | work with some of the samples; leave one out; take it back |
| 5, 6 Reads, reference | replace them; the steps that follow are repeated |
| 7 Groups and comparisons | edit and confirm the design |
| 8 Clean up | see below |
| 9 Dry run | show the commands, run nothing |
| 11, 12, 13 | all steps in detail, the report, what differs between two runs |
| 14 Bundle | share or archive |
| 15 Check everything | read all files again; nothing is changed |
| 16 One sample | does a result depend on a single sample? |

You can stop at any time with Ctrl+C or by closing the terminal: running programs are stopped, partial files are never
used, and samples that were finished are not repeated.

If you change samples, groups or settings, results that no longer describe the project are moved to `superseded/`.
They are not deleted, and they are not part of the report.

## Preparing references ahead of time

**Main menu → 5. References** shows the catalog and everything already prepared in the shared
store (`reference_store`), and offers:

* **Download and prepare a reference now** — no project needed. Pick a catalog package, search NCBI for any
  organism, or give local files; it downloads, verifies checksums, validates and builds the HISAT2 index into
  the store. Useful for starting a large genome (human takes 1–2 hours) before you have data.
* **Select/change the reference of a project.**
* **Delete a prepared reference** (asks you to type the folder name; projects using it would re-download).

Projects then pick it instantly under *Existing reference/index*, which lists prepared references as `[ready]`
and any folder containing a FASTA + GTF pair as `[needs index]`.

## Validating a project

**Main menu → 3**, or without menus:

```bash
rnaseq-pipeline --validate-project ~/rnaseq_projects/RNAseq_MyStudy
```

It re-hashes every recorded output, re-runs the integrity checks (for example BAM quickcheck and the independent
DESeq2 re-derivation), re-checks the report against the result files and the manifest for completeness, checks the
installed tools, and looks for stored credentials. It ends with an **area summary** (system, installation,
configuration, data, reference, QC, alignment, quantification, design, DESeq2 + results, report, security, resume,
scientific validation) and the lists of **blocking** and **non-blocking** issues. The result is
`PROJECT HEALTH: PASS`, `WARNING` (for example not finished yet; the next step is named) or `FAIL` (stages that
will re-run when you resume). The menu version can optionally re-read every FASTQ file.

## Changing things later

* **Reference:** project menu → 6. Alignment and every later stage will re-run.
* **Design / contrasts:** project menu → 7. Only DESeq2 and the report re-run.
* **Parameters:** main menu → 7, or *Change settings* on a stage screen, or edit `config/project_config.yaml`.
  Every value is validated. Stages whose results depend on a changed value (for example fastp, HISAT2 or
  featureCounts options, alpha, the log2FC threshold) are shown as INVALID with the setting named, and re-run when you
  continue; later stages follow. Settings that do not change results (for example threads) invalidate nothing.
* **Samples:** project menu → 4. Re-include failed samples after fixing them, or exclude samples.

## Reading the results

Open `reports/final_pipeline_report.html`. It is one file, works without internet, and starts with the outcome, then
a table in which you can search for a gene, the plots with an explanation of each, your decisions, a methods text for
a paper, and the quality of every sample.

* **padj** is the p-value corrected for testing many genes; **log2FC** 1 means twofold. A gene is called up or down if
  padj < 0.05 and |log2FC| ≥ 1 (both can be changed; the report states what was used).
* **`NA` in padj** is not an error: the gene had too few reads, or an extreme value in one sample, and was not judged.
* **Top tables** sort by padj. A gene at the top is the best supported change, not the largest or most important.
* **shrunk log2FC** is a cautious estimate for ranking and plots; the calls use the unshrunk value.
* **Pilot subset**: a report with this warning comes from the first reads only. Use it to test the settings, never for
  conclusions.
* **Does it depend on one sample?** (project menu 16, optional) repeats the test without each sample. A gene that
  disappears without one sample is not wrong, but deserves a look. The main results do not change. It cannot find
  swapped labels.
* **Share of reads that were counted**: reads that fit several places equally well (often ribosomal RNA) are not counted.
  A low share is not an error, but fewer reads for genes means that fewer differences can be found.
* The program cannot know whether a sample was labelled wrongly from the start. Look at the PCA plot and at genes whose
  behaviour you know (for example the gene that was knocked out).

## Where to look

| What | File |
|---|---|
| Overview of the folder | `README.txt` and `results_index.json` in the project |
| Report | `reports/final_pipeline_report.html` |
| Tables for each comparison | `results/deseq2/<comparison>/` (full, significant, up, down, top tables, `statistics.txt`) |
| Counts per gene | `counts/gene_count_matrix.tsv` (raw), `results/tables/` (normalised) |
| Plots (PNG + PDF) | `results/plots/`; the numbers behind each plot are saved next to the tables |
| For R users | `results/deseq2/dds.rds`: `dds <- readRDS("dds.rds")`; the complete DESeq2 object |
| Sample names and original files | `sample_map.tsv` |
| Runs, with settings and outcome | `runs/` |
| Messages; warnings and errors only | `logs/pipeline.log`; `logs/pipeline_errors.log` |
| Every command | `logs/command_history.log` |

## Sharing, archiving, moving

* **Share results:** project menu 14, or `rnaseq-pipeline --project DIR --export results.zip`. It holds counts, tables,
  plots, report and methods. Folder names of your computer, access keys and e-mail addresses are removed. Sample names
  and everything you typed as groups or titles stay: read them before you send data about people.
* **Archive:** `--export-kind project`, with `--include reads` and `--include reference` if these should be inside.
* **Move a project:** copy the whole folder; it can be opened from anywhere. If reads or references outside it were
  moved, use `--relink OLD NEW`.

## Cleaning up

Project menu → 8 *Clean up intermediate files* offers only files whose downstream outputs are validated: trimmed FASTQ
after the BAMs are validated, `.sra` caches after the FASTQs are validated, and temporary files. Raw data, references and BAMs are
never offered.
