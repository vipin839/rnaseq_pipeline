# Checklist: a publication that others can repeat

**The study**

- [ ] Reads are in a public archive (SRA, ENA, GEO), with accession; protocol, strandedness and replicates are described.
- [ ] Every sample left out is named, with the reason; the decision was not made by looking at the result.
- [ ] The comparison, its direction and the thresholds were fixed before the test, or the text says that they were not.

**The analysis** (all of it is in the project; the report shows it)

- [ ] Version of this program and of every tool: `logs/software_versions.tsv`, report section on software.
- [ ] Reference: provider, assembly, annotation release, SHA-256 of both files: `pipeline_manifest/manifest.json`.
- [ ] Settings and decisions: `config/project_config.yaml`; decisions in the report.
- [ ] The project was not a pilot subset (the report would say so at the top).
- [ ] `rnaseq-pipeline --validate-project DIR` ends with `PROJECT HEALTH: PASS`. A warning is explained in the text.

**What to deposit**

- [ ] `--export results.zip` (counts, tables, plots, report, methods, checksums), checked with `--verify-export`.
- [ ] Sample names and group names in it do not identify people.
- [ ] For a complete archive: `--export-kind project`.

**What the text may claim**

- [ ] Methods text of the report, read and corrected by a person; all tools cited.
- [ ] "Significant" means: padj below the limit **and** the change at least as large as the threshold.
- [ ] That the pipeline ran without error is not presented as evidence for a biological conclusion.
- [ ] Important genes were confirmed by another method or data set, or the text says that they were not.

**For a paper about this software** (nothing of this is claimed yet)

- [ ] Archived release with DOI, tests passing on the released files, results of `benchmarks/fault_study.py` deposited.
- [ ] Studies in docs/EVALUATION_PLAN.md done, or named as missing.
