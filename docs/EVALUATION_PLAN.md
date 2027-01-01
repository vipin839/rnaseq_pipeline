# Evaluation: what was measured, and what is planned

This page separates three things that are easily mixed up:

1. **Measured here**: behaviour on simulated reads with known truth, and on the small real data sets in docs/TESTING.md.
2. **Planned**: studies with published reference samples, comparisons with other programs, and a usability study. None
   of them has been done. There are no results, and nothing here may be quoted as one.
3. **Later, optional**: two possible modules.

## 1. Fault experiment (done; repeat it with one command)

```bash
python benchmarks/fault_study.py OUT_FOLDER            # about 9 minutes with 9 cores; needs the installed programs
```

A project A is run cleanly. One thing is changed (B). A is continued under B, and B is also run independently in a new
folder with its own reference store. Both must agree: sample order, every count, missing values, calls, and
every number within a relative tolerance of 1e-6, fixed before the experiment.

Four outcomes are counted separately: *noticed and corrected*, *stopped with an explanation*, *work repeated without need* (false alarm; measured
with unchanged controls) and *finished with a wrong result* (silent error). The case "two samples mislabelled before the
project was made" cannot be detected by any program from these data, and is reported as such, not as a success. The
results of the last run are in the file `SUMMARY.md` of the output folder.

Limits: six simulated samples, 60 genes, one kind of design. The rates describe the listed faults, not all faults.

## 2. Reference samples (planned)

| | SEQC/MAQC | Quartet |
|---|---|---|
| Why | large, known differences; measured by qPCR as well | small, realistic differences |
| Data | samples A and B, 5 + 5: GEO GSE49712 (BioProject PRJNA214799). Complete project: GSE47774 (PRJNA208369) | the accessions given in the two papers below |
| Paper | doi:10.1038/nbt.2957 | doi:10.1038/s41587-023-01867-9; doi:10.1038/s41467-024-50420-y |
| Truth | published qPCR values of sample A and B; mixtures C = 3A+B and D = A+3B | reference fold changes published with the material |

A and B of SEQC are technical replicates of two RNA pools. They test measurement, **not** biological variation, and p-values from
them must not be read as if they did.

Steps, fixed before data are looked at:

1. Read and note the access conditions and licence. Check free disk space (roughly 10–20 GB per human sample, plus 10 GB for
   the reference). Start with a pilot of 1 million reads per sample.
2. Create the project with `--create-project`: catalogue reference GRCh38 (GENCODE), default settings, groups A and B.
3. Primary measures: correlation and root-mean-square difference of log2FC against the reference values, for genes
   above the count filter; share of genes with the right direction, in classes of size of change. Secondary: calls at
   padj < 0.05 and |log2FC| ≥ 1, with numerators and denominators.
4. False positives: split five replicates of A into two groups in all ten ways (2 against 3) and count the calls.
5. Report genes that were not evaluable. Do not leave any out silently.

## 3. Comparison with other programs (planned)

Only tasks that both programs do, with the same reads, genome, annotation and decisions. Fixed versions are written
into the protocol before the first run. Features named in documentation and measured results go into separate tables.

| Program | Shared task | How to keep it fair |
|---|---|---|
| nf-core/rnaseq + nf-core/differentialabundance (doi:10.1038/s41587-020-0439-x) | reads → counts → DESeq2 | aligner HISAT2 or a second table for its default; the same GTF; (a) complete runs, (b) both statistics from **one** count matrix |
| NASA GeneLab consensus pipeline (doi:10.1016/j.isci.2021.102361) | reads → counts → DESeq2 | it uses other tools (STAR, RSEM), so differences belong to the method, not to the quality of a program |
| RNAlysis (doi:10.1186/s12915-023-01574-6) | count matrix → DESeq2 | the same matrix only |
| PyDESeq2 (doi:10.1093/bioinformatics/btad547) | count matrix → test | exploratory: another implementation; differences are listed, agreement is no proof |

Measures: the same tables as in the fault experiment, elapsed time, memory, disk; and for each fault of section 1, what
the other program does. A program without automatic resume is not "worse" there; the case is reported as *not offered*.

## 4. Usability study (planned; no one was asked and nothing was measured)

People: biologists who have not used a command line for data analysis. It needs the approval that the institution requires, and
informed consent; no personal data in the records.

| Task | Done when | Points |
|---|---|---|
| Install and pass the check | `--check` shows PASS or WARNING | 0 not / 1 with help / 2 alone |
| Make a project from six local files and a sample sheet | project page shows six samples | 0–2 |
| Find out why a prepared faulty sheet is refused, and correct it | accepted | 0–2 |
| Decide on trimming, and say why | reason agrees with the evidence shown | 0–2 |
| Define groups and direction of the comparison | "up" is explained correctly | 0–2; **0 if the direction is wrong** |
| Stop, reopen, continue | finished, without starting again | 0–2 |
| Find one named gene in the report and say whether it changed | correct, including one gene with `NA` | 0–2 |
| Write a bundle that can be sent to a colleague | verified bundle | 0–2 |

Also: time per task, number of wrong decisions that the person did not notice, and the System Usability Scale. Wrong decisions
that go unnoticed are the main measure, not speed.

## 5. Possible optional modules (not part of this release, not installed, not advertised)

Both would come after the reliability studies, each with its own records, an explicit question to the user, and tests for
"switched off", "failed", "skipped" and "nothing found".

* **Alternative splicing (rMATS, doi:10.1073/pnas.1419161111).** Needs verified alignments and the matching annotation; a count table is
  not enough. To check: read layout and length, strand, order of the comparison, coordinates, reads per event,
  inclusion between 0 and 1, sign of the difference, false discovery rate. Tests: a simulated skipped exon, a case without
  change, the comparison reversed, another annotation.
* **Gene co-expression networks (WGCNA, doi:10.1186/1471-2105-9-559).** Transformed expression of all filtered genes, not only of
  significant ones, and matched traits. Below 15 independent samples per network (after exclusions): skipped; 15–19:
  warning; aim for 20 or more. The six-sample example must be skipped. To check: batch effects, outliers, stability of modules,
  corrected trait associations. Tests: sample names that do not match; simulated groups of correlated genes. No causal claims.

Outside the scope: single-cell and spatial data, other aligners, time courses, interactions, continuous
covariates, containers, clusters, native Windows or macOS.
