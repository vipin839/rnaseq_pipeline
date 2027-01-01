# Headless interface (contract version 1)

The pipeline is interactive: it explains each scientific decision and asks. Programs that drive it (for example the
RNA Sequencing Workflow web application) use the **headless interface** instead. It runs the same steps, checks and
checkpoints. The only difference is where the answers come from: a decisions file, written by the caller after a
person has made the decision. A question without a recorded answer is never guessed. The run stops and reports the
question.

`rnaseq-pipeline --describe` prints this contract as JSON: steps, decision keys, exit codes, reference packages and
the settings a caller may change.

## 1. Create a project

```
rnaseq-pipeline [--config FILE] [--projects-dir DIR] --create-project spec.json
```

`spec.json`:

```json
{
  "contract_version": 1,
  "name": "Liver_study",
  "client": "rnaseq_pipeline_web 0.1.0",
  "samples": [
    {"id": "Ctrl1", "r1": "/abs/path/Ctrl1_R1.fastq.gz", "r2": "/abs/path/Ctrl1_R2.fastq.gz"},
    {"id": "Ctrl2", "r1": "/abs/path/Ctrl2_R1.fastq.gz", "r2": "/abs/path/Ctrl2_R2.fastq.gz"}
  ],
  "import_mode": "symlink",
  "reference": {"kind": "catalog", "package": "yeast_ensembl_112"},
  "config": {"threads": 4}
}
```

- **Library type.** `"library_type": "bulk"` states that the user confirmed that all samples are bulk RNA-seq (not
  single-cell, single-nucleus or spatial). Any other value is refused. The field is optional, so specs of older clients
  stay valid; without it the first run stops with exit 75 and the yes/no decision `library.confirm_bulk`. A client must
  show this question to the user and must not answer it by itself.
- **Samples are explicit.** The caller shows the detected pairing to the user and sends the confirmed list. Paths
  must be absolute, existing FASTQ files, and no file may be given twice. There is one layout per project (all paired-end or all single-end), and at
  least 2 samples. An optional `bio_unit` groups technical runs of one library.
- **Reference.** Either `{"kind": "catalog", "package": KEY}`, with keys from `--describe`, or
  `{"kind": "custom", "fasta", "gtf", "organism", "assembly", "annotation_assembly", "annotation_release"}`. A custom
  genome and annotation built on different assemblies are rejected; headless mode has no override.
- **Settings.** `config` accepts only the keys in `config_allowlist` and is validated like any configuration. `import_mode` is
  `symlink` (default) or `copy`; any other value is refused.
- **Output.** stdout carries only JSON: `{"project_dir", "project_id", "samples", "reference"}`. On error, exit code 2
  and `{"error": {"problem", "remedy"}}`. Progress messages go to stderr.

## 2. Run

```
rnaseq-pipeline [--config FILE] --headless-run PROJECT_DIR [--decisions FILE] [--events FILE]
```

- **Exit codes:** `0` completed · `1` failed · `2` usage/contract error · `75` awaiting a decision · `76` stopped
  (by a recorded answer such as "Stop pipeline", or a refused precondition such as insufficient disk space) ·
  `143` terminated by SIGTERM/SIGHUP.
- **Running again** (after recording an answer, after a failure was fixed, or after a crash) continues where the run
  stopped. Completed steps are revalidated from their checkpoints and are not repeated. The step that asked is
  repeated from its start. Its partial outputs are never accepted.
- **One run per project.** The project lock refuses a second concurrent run.
- **Stopping a run:** send SIGTERM to the process group. The running tools are stopped, `*.partial` outputs are never
  used, and the next run resumes.

### Files written in `PROJECT_DIR/headless/`

| File | Content |
|---|---|
| `status.json` | Removed when a run starts and written last, atomically: while it is absent the run is active, or was killed before it could report. `state` (`completed`, `failed`, `awaiting_decision`, `stopped`, `terminated`), `exit_code`, `stage`, `finished_at`; `error` {stage, sample, problem, cause, remedy, impact, retry} when failed; `decision_request` when awaiting a decision; `warnings` (count) when completed. |
| `events.jsonl` | Append-only events, one JSON object per line, each with `contract_version`, `time`, `ts`, `type` and `stage`. Types: `run_started`, `stage_started` {index, title}, `stage_valid`, `stage_completed` {summary}, `stage_failed` {problem}, `stage_stopped` {reason}, `message` {level, message}, `decision_required` {key, fingerprint}, `decision_applied` {key, value}, `decision_implied` {key}, `run_finished` {state, exit_code}. |
| `decision_request.json` | The open question (see below). Removed when the next run starts. |
| `decisions.json` | Written by the **caller**: the recorded answers. |
| `decisions_applied.jsonl` | Every answer the pipeline used: who gave it and when, the value and the question fingerprint. It is copied into `pipeline_manifest/manifest.json` → `headless_decisions`. |

## 3. Decisions

A decision request:

```json
{"contract_version": 1, "key": "strandedness.accept_inferred", "kind": "yes_no",
 "fingerprint": "3f0c…", "stage": "strandedness_determined",
 "prompt": "Use 'reverse' strandedness for featureCounts/StringTie2?", "description": "…",
 "options": null, "allowed": null, "default": true, "extra": {"confidence": "high", "note": "…"},
 "context": [{"decision": "…", "why": "…", "consequence": "…", "options": "…"}],
 "evidence": ["… the lines the terminal user would have seen above the question …"],
 "problems": [], "stale_answer": false, "requested_at": "…"}
```

The caller records the answer in `decisions.json`:

```json
{"contract_version": 1, "answers": {
  "strandedness.accept_inferred": {"value": true, "fingerprint": "3f0c…",
                                    "answered_by": "user@example.org", "answered_at": "2026-10-28T10:00:00+00:00"}}}
```

- **Fingerprint.** The fingerprint identifies the concrete question: key, prompt, options and relevant evidence. An
  answer given for another fingerprint is not used. The question is asked again with `stale_answer: true`, for
  example when re-run data led to a different inference.
- **Value types** by `kind`:
  - `yes_no`: `true`/`false`.
  - `choose`: an option index, which must be in `allowed` when that is given.
  - `choose_many`: a list of indices.
  - `text`: a string.
  - `design`: an object, see below.
- **Invalid answers** are not used. The question is asked again with the reasons in `problems`.

| Key | Kind | Question |
|---|---|---|
| `samples.continue_after_failures` | yes_no | Some samples failed a step: continue with the rest? `extra.stage`, `extra.failed`. |
| `quality_gate.trimming` | choose | 0 = accept the recommendation, 1 = run fastp, 2 = skip trimming, 4 = stop. Option 3 (review) is not offered: the per-sample review is in `evidence`. |
| `quality_gate.continue_with_review_samples` | yes_no | Continue with samples flagged REVIEW (trimming skipped)? |
| `reference.use_alternative_feature_type` | yes_no | The annotation has no usable exons: count another feature type? |
| `reference.build_index_despite_low_memory` | yes_no | Build the HISAT2 index although RAM looks insufficient? |
| `storage.proceed_when_borderline` | yes_no | Free disk space is borderline for the next step: proceed? |
| `alignment.start_despite_low_memory` | yes_no | Start the alignment although RAM looks insufficient? |
| `strandedness.resolve_conflict` | choose | Configured and inferred strandedness disagree: 0 = configured, 1 = inferred. |
| `strandedness.accept_inferred` | yes_no | Use the inferred strandedness? If false, `strandedness.select` follows. |
| `strandedness.select` | choose | 0 = unstranded, 1 = forward, 2 = reverse. |
| `count_matrix.sum_technical_replicates` | yes_no | Sum runs of the same biological sample? `extra.groups`. |
| `library.confirm_bulk` | yes_no | Are all samples bulk RNA-seq? Asked in the first step that runs, once; again only for new or replaced samples. `extra` has `samples` and `evidence`. Projects of older versions are asked when a step has to run again; finished results stay valid. |
| `design.confirm` | design | The experimental design (below). |

**`design.confirm`.** The request's `extra` has `samples` (in count-matrix order), `sample_info` and `public_fields`
(public metadata, for reference only), `default_formula` and `config_reference_level`. The answer:

```json
{"columns": ["condition", "batch"],
 "rows": {"Ctrl1": {"condition": "Control", "batch": "b1"}, "…": {}},
 "formula": "~ batch + condition", "reference": "Control",
 "contrasts": [["Treatment", "Control"]]}
```

Every sample must be listed, and the reference level must be given explicitly. `contrasts` may be omitted, meaning
each level against the reference. The design is validated exactly as in the terminal, and an invalid design is
asked again with the reasons. The checks are:
- the formula is additive and valid;
- no value is empty;
- every level has at least 2 replicates;
- the design is full rank (no confounding);
- there are residual degrees of freedom;
- the reference and contrasts are valid levels.

`deseq2.proceed`, the terminal's "ready to start DESeq2?", is implied by submitting the job. It is recorded with
`implied_by_submission: true` and never asked.

## 4. Compatibility

- `contract_version` is in every file. A caller must refuse to drive a pipeline whose contract version it does not
  support.
- Adding an event type or an optional field does not change the version.
- Removing or renaming a field, a decision key or an exit code does.
- The test `tests/integration/test_headless.py` exercises the whole contract on the synthetic dataset with known
  truth.
