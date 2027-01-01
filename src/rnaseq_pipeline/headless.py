"""Headless (non-interactive) execution for programmatic callers such as a web application.

The interactive pipeline asks the user at every scientific decision. In headless mode the same questions are
answered from a decisions file instead of the keyboard. A question that has no recorded answer is never
guessed: the pipeline writes a machine-readable decision request, stops with EXIT_DECISION, and is started
again after the caller has recorded the answer. Completed steps are kept by their checkpoints, so the next run
continues at the step that asked.

The contract (file formats, exit codes, decision keys) is documented in docs/HEADLESS_CONTRACT.md and is
versioned by CONTRACT_VERSION. Every change that a caller could notice increments it.
"""
import hashlib
import io
import json
import os
import sys
import time
from collections import deque
from datetime import datetime, timezone
from pathlib import Path

from .evidence import write_json
from .secrets import scrub_data

CONTRACT_VERSION = 1

EXIT_OK = 0             # every step completed and validated
EXIT_FAILED = 1         # a step failed (status.json has the structured error)
EXIT_USAGE = 2          # wrong arguments, unreadable decisions file, not a project
EXIT_DECISION = 75      # stopped at a decision without a recorded answer (status.json has the request)
EXIT_STOPPED = 76       # stopped by a recorded answer (e.g. "Stop pipeline") or a refused precondition
EXIT_TERMINATED = 143   # SIGTERM/SIGHUP: running tools were stopped; partial outputs are never used

KINDS = ("yes_no", "choose", "choose_many", "text", "design")

# Every question the pipeline can ask while running its steps. A prompt reached in headless mode without one of
# these keys is a contract violation and fails the run (it is never answered with a default).
DECISION_KEYS = {
    "library.confirm_bulk": "are all samples bulk RNA-seq (not single-cell, single-nucleus or spatial)?",
    "samples.continue_after_failures": "some samples failed a step; continue with the remaining ones?",
    "quality_gate.trimming": "trim adapters/low-quality ends with fastp, or not",
    "quality_gate.continue_with_review_samples": "continue although samples are flagged REVIEW",
    "reference.use_alternative_feature_type": "the annotation has no usable exon features; count another type?",
    "reference.build_index_despite_low_memory": "build the HISAT2 index although RAM looks insufficient?",
    "storage.proceed_when_borderline": "free disk space is borderline for the next step; proceed?",
    "alignment.start_despite_low_memory": "start the alignment although RAM looks insufficient?",
    "strandedness.resolve_conflict": "configured and inferred strandedness disagree; which one to use",
    "strandedness.accept_inferred": "use the inferred library strandedness?",
    "strandedness.select": "select the library strandedness manually",
    "count_matrix.sum_technical_replicates": "sum the counts of runs from the same biological sample?",
    "design.confirm": "sample groups, covariates, formula, reference level and contrasts for DESeq2",
}

# Confirmations whose only purpose in the terminal is "are you ready to start the next step". In headless mode the
# submission of the job is that confirmation; it is recorded as such and never asked.
IMPLIED_BY_SUBMISSION = {"deseq2.proceed"}


class DecisionRequired(BaseException):
    """Raised when a question has no recorded answer. BaseException, so no `except Exception` can swallow it."""

    def __init__(self, key):
        super().__init__(key)
        self.key = key


class ContractError(Exception):
    """The caller supplied an answer that does not fit the question, or the pipeline reached an unkeyed prompt."""


def utcnow():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _atomic_json(path, data):
    write_json(path, scrub_data(data))


def fingerprint(kind, key, prompt, options, extra):
    """Identifies one concrete question. An answer recorded for another fingerprint (the evidence or the options
    changed since it was given) is not applied; the question is asked again."""
    blob = json.dumps({"kind": kind, "key": key, "prompt": prompt, "options": options, "extra": extra},
                      sort_keys=True, default=str)
    return hashlib.sha256(blob.encode()).hexdigest()[:32]


def load_decisions(path):
    """{key: {"value": ..., "fingerprint": ..., "answered_by": ..., "answered_at": ...}}"""
    path = Path(path)
    if not path.exists():
        return {}
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or data.get("contract_version") != CONTRACT_VERSION:
        raise ContractError(f"decisions file {path} must be an object with contract_version {CONTRACT_VERSION}")
    answers = data.get("answers") or {}
    if not isinstance(answers, dict):
        raise ContractError("decisions file: 'answers' must be an object")
    for k, rec in answers.items():
        if k not in DECISION_KEYS or not isinstance(rec, dict) or "value" not in rec or "fingerprint" not in rec:
            raise ContractError(f"decisions file: invalid answer for '{k}' (unknown key or missing value/fingerprint)")
    return answers


class _Tee(io.TextIOBase):
    """Passes output through and keeps the recent lines: the evidence shown with a decision request is exactly
    what the terminal user would have seen above the question."""

    def __init__(self, stream, sink):
        self._stream, self._sink, self._buf = stream, sink, ""

    def write(self, s):
        self._stream.write(s)
        self._buf += s
        while "\n" in self._buf:
            line, self._buf = self._buf.split("\n", 1)
            self._sink(line)
        return len(s)

    def flush(self):
        self._stream.flush()

    def isatty(self):
        return False


class Session:
    """State of one headless run: recorded answers, the event stream and the evidence for the next question."""

    def __init__(self, project_root, decisions_path=None, events_path=None):
        root = Path(project_root)
        self.dir = root / "headless"
        self.dir.mkdir(parents=True, exist_ok=True)
        self.decisions_path = Path(decisions_path) if decisions_path else self.dir / "decisions.json"
        self.events_path = Path(events_path) if events_path else self.dir / "events.jsonl"
        self.request_path = self.dir / "decision_request.json"
        self.status_path = self.dir / "status.json"
        self.applied_path = self.dir / "decisions_applied.jsonl"
        self.answers = load_decisions(self.decisions_path)
        self.stage = None
        self.last_error = None
        self.stop_reason = None
        self.context = []                 # ui.explain() blocks since the last question
        self.lines = deque(maxlen=300)    # printed lines since the current step started
        self.validation_problems = {}     # key -> problems with the last answer (shown in the next request)
        self.warnings = 0
        self._events = open(self.events_path, "a", encoding="utf-8")
        self._stdout = None
        # The caller holds the project lock, so no other run is using these files. An old request or final status is
        # obsolete once a new run starts: if this run is killed, it must not look like the outcome of the old one.
        self.request_path.unlink(missing_ok=True)
        self.status_path.unlink(missing_ok=True)

    # ---------------------------------------------------------------- output capture / events
    def capture_output(self):
        self._stdout = sys.stdout
        sys.stdout = _Tee(sys.stdout, self.lines.append)

    def close(self):
        if self._stdout is not None:
            sys.stdout = self._stdout
            self._stdout = None
        self._events.close()

    def emit(self, type_, **fields):
        rec = {"contract_version": CONTRACT_VERSION, "time": utcnow(), "ts": time.time(), "type": type_,
               "stage": self.stage, **fields}
        self._events.write(json.dumps(scrub_data(rec), default=str) + "\n")
        self._events.flush()

    def message(self, level, text):
        if level == "WARNING":
            self.warnings += 1
        self.emit("message", level=level, message=text)

    def stage_started(self, index, key, title):
        self.stage = key
        self.lines.clear()
        self.context = []
        self.emit("stage_started", index=index, title=title)

    def note_explain(self, block):
        self.context.append(block)

    # ---------------------------------------------------------------- questions
    def answer(self, kind, key, prompt, options=None, default=None, allowed=None, extra=None, validate=None):
        """The recorded answer to a question, or DecisionRequired after writing the request."""
        if key in IMPLIED_BY_SUBMISSION:
            self.emit("decision_implied", key=key, prompt=prompt)
            self._record_applied(key, True, None, implied=True)
            return True
        if key not in DECISION_KEYS:
            raise ContractError(f"interactive prompt without a headless decision key reached: {prompt!r}")
        fp = fingerprint(kind, key, prompt, options, extra)
        rec = self.answers.get(key)
        if rec is not None and rec.get("fingerprint") == fp:
            try:
                value = self._check(kind, rec["value"], options, allowed)
                if validate is not None:
                    value = validate(value)
            except (ValueError, ContractError) as e:
                self.validation_problems[key] = [str(e)]
                self.answers.pop(key, None)   # ask again, with the problem shown in the request
            else:
                self.validation_problems.pop(key, None)
                self._record_applied(key, value, fp, rec=rec)
                self.context = []
                return value
        request = {"contract_version": CONTRACT_VERSION, "key": key, "kind": kind, "fingerprint": fp,
                   "stage": self.stage, "prompt": prompt, "description": DECISION_KEYS[key],
                   "options": options, "allowed": allowed, "default": default, "extra": extra,
                   "context": self.context, "evidence": list(self.lines),
                   "problems": self.validation_problems.get(key, []),
                   "stale_answer": rec is not None and rec.get("fingerprint") != fp, "requested_at": utcnow()}
        _atomic_json(self.request_path, request)
        self.emit("decision_required", key=key, fingerprint=fp, prompt=prompt)
        raise DecisionRequired(key)

    def problem(self, key, problems):
        """Reject an answer after the caller-side checks (e.g. an invalid design): ask again with the reasons."""
        self.validation_problems[key] = list(problems)
        self.answers.pop(key, None)

    @staticmethod
    def _check(kind, value, options, allowed):
        if kind == "yes_no":
            if not isinstance(value, bool):
                raise ContractError("answer must be true or false")
        elif kind == "choose":
            if not isinstance(value, int) or isinstance(value, bool) or not 0 <= value < len(options):
                raise ContractError(f"answer must be an option index 0..{len(options) - 1}")
            if allowed is not None and value not in allowed:
                raise ContractError(f"option {value} is not available in headless mode")
        elif kind == "choose_many":
            if not isinstance(value, list) or not value or any(
                    not isinstance(i, int) or isinstance(i, bool) or not 0 <= i < len(options) for i in value):
                raise ContractError("answer must be a non-empty list of option indices")
            value = sorted(set(value))
        elif kind == "text":
            if not isinstance(value, str):
                raise ContractError("answer must be text")
        elif kind == "design":
            if not isinstance(value, dict):
                raise ContractError("answer must be a design object")
        return value

    def _record_applied(self, key, value, fp, rec=None, implied=False):
        entry = {"time": utcnow(), "stage": self.stage, "key": key, "value": value, "fingerprint": fp,
                 "implied_by_submission": implied}
        if rec:
            entry.update(answered_by=rec.get("answered_by"), answered_at=rec.get("answered_at"))
        with open(self.applied_path, "a", encoding="utf-8") as f:
            f.write(json.dumps(scrub_data(entry), default=str) + "\n")
        if not implied:
            self.emit("decision_applied", key=key, value=value)

    # ---------------------------------------------------------------- final status
    def finish(self, state, exit_code, **fields):
        status = {"contract_version": CONTRACT_VERSION, "state": state, "exit_code": exit_code,
                  "stage": self.stage, "finished_at": utcnow(), **fields}
        if state == "awaiting_decision" and self.request_path.exists():
            status["decision_request"] = json.loads(self.request_path.read_text(encoding="utf-8"))
        _atomic_json(self.status_path, status)
        self.emit("run_finished", state=state, exit_code=exit_code)
        return exit_code


def applied_decisions(project_root):
    """Decisions applied in headless runs (for the provenance manifest)."""
    p = Path(project_root) / "headless" / "decisions_applied.jsonl"
    if not p.exists():
        return []
    return [json.loads(line) for line in p.read_text(encoding="utf-8").splitlines() if line.strip()]


# ============================================================================ project creation / description

# Settings a caller may set when creating a project (validated by config.require_valid afterwards). Paths that
# decide where data is written (projects_dir, reference_store) are deployment settings, not user settings.
CONFIG_ALLOWLIST = ("threads", "max_memory_gb", "trim_adapters", "strandedness", "design_formula", "alpha",
                    "log2fc_threshold", "lfc_shrinkage", "transformation", "top_n_genes", "reference_store")


def create_project(spec, projects_dir, base_cfg):
    """Create a project from a JSON spec without any prompt. Returns a JSON-serialisable description.

    The spec names every sample and its files explicitly (the caller has shown the pairing to the user and had it
    confirmed); nothing is grouped or renamed here."""
    from . import PipelineError, data_manager, reference_manager, system_check
    from . import config as C
    from . import validators as V
    from .checkpoint import Checkpoints
    from .project import Project

    if not isinstance(spec, dict) or spec.get("contract_version") != CONTRACT_VERSION:
        raise ContractError(f"project spec must be an object with contract_version {CONTRACT_VERSION}")
    name = V.project_name(str(spec.get("name") or ""))
    overrides = spec.get("config") or {}
    if not isinstance(overrides, dict):
        raise ContractError("'config' must be an object")
    mode = spec.get("import_mode") or "symlink"
    if mode not in ("symlink", "copy"):
        raise ContractError("import_mode must be 'symlink' or 'copy'")
    unknown = sorted(set(overrides) - set(CONFIG_ALLOWLIST))
    if unknown:
        raise ContractError(f"config keys not allowed in a project spec: {', '.join(unknown)}")
    cfg = C.deep_merge(base_cfg, overrides)
    C.require_valid(cfg, os.cpu_count())

    library = spec.get("library_type")       # optional; without it the first run asks 'library.confirm_bulk'
    if library not in (None, "bulk"):
        raise ContractError("library_type must be 'bulk'; single-cell, single-nucleus and spatial data are not supported")

    raw = spec.get("samples")
    if not isinstance(raw, list) or len(raw) < 2:
        raise ContractError("'samples' must list at least 2 samples")
    samples, ids = [], set()
    for r in raw:
        if not isinstance(r, dict) or any(not isinstance(r.get(k), (str, type(None))) for k in ("r1", "r2")):
            raise ContractError("every entry of 'samples' must be an object with an id and file names")
        sid = V.sample_name(str(r.get("id") or ""))
        if sid in ids:
            raise ContractError(f"duplicate sample id {sid}")
        ids.add(sid)
        files = []
        for mate in ("r1", "r2"):
            f = r.get(mate)
            if f is None:
                files.append(None)
                continue
            fp = Path(f)
            if not fp.is_absolute() or not fp.is_file() or not data_manager.FASTQ_EXT.search(fp.name):
                raise ContractError(f"sample {sid}: {mate} must be an existing FASTQ file given by absolute path")
            files.append(fp.resolve())
        if files[0] is None:
            raise ContractError(f"sample {sid}: r1 is required")
        bio = V.sample_name(str(r.get("bio_unit") or sid))
        samples.append({"id": sid, "r1": files[0], "r2": files[1], "bio_unit": bio})
    if len({s["r2"] is None for s in samples}) > 1:
        raise ContractError("mixture of paired-end and single-end samples (one layout per project)")

    data_manager.check_distinct_files(samples)

    ref_spec = spec.get("reference") or {}
    if not isinstance(ref_spec, dict) or not isinstance(ref_spec.get("package"), (str, type(None))):
        raise ContractError("'reference' must be an object; its 'package' is a name")
    kind = ref_spec.get("kind")
    if kind == "catalog":
        cat = C.load_catalog()
        key = ref_spec.get("package")
        pkg = cat["packages"].get(key)
        if pkg is None:
            raise ContractError(f"unknown reference package {key!r}")
        ref = {"id": key, "kind": "catalog", "package": pkg, "organism": pkg["organism"], "source": pkg["source"],
               "assembly": pkg["assembly"], "annotation_assembly": pkg["assembly"],
               "annotation_release": pkg["annotation_release"],
               "label": f"{pkg['assembly']} / {pkg['annotation_release']}"}
    elif kind == "custom":
        fasta, gtf = Path(str(ref_spec.get("fasta") or "")), Path(str(ref_spec.get("gtf") or ""))
        for f in (fasta, gtf):
            if not f.is_absolute() or not f.is_file():
                raise ContractError(f"custom reference file not found (absolute path required): {f}")
        organism = V.project_name(str(ref_spec.get("organism") or ""))
        ga = V.project_name(str(ref_spec.get("assembly") or ""))
        aa = V.project_name(str(ref_spec.get("annotation_assembly") or ga))
        if reference_manager._norm(ga) != reference_manager._norm(aa):
            raise ContractError(f"genome assembly {ga} and annotation assembly {aa} differ: coordinates would not "
                                "match (no override in headless mode)")
        rel = str(ref_spec.get("annotation_release") or "unknown")
        ref = {"id": reference_manager.custom_id(fasta, gtf), "kind": "custom", "fasta": str(fasta.resolve()),
               "gtf": str(gtf.resolve()), "organism": organism, "source": "custom", "assembly": ga,
               "annotation_assembly": aa, "annotation_release": rel, "label": f"{organism} {ga} / {rel} (custom)",
               "override_compatibility": False}
    else:
        raise ContractError("reference.kind must be 'catalog' or 'custom'")
    ref["store"] = str(reference_manager.store_dir(cfg, ref))

    info = system_check.collect(projects_dir)
    crit, _warns = system_check.assess(info, cfg=cfg)
    if crit:
        raise PipelineError("location not suitable for a project: " + "; ".join(crit))
    p = Project.create(name, projects_dir, base_config=cfg)
    p.lock()
    try:
        created_on = p.path("pipeline_manifest", "system_at_creation.txt")   # the report writes its own record later
        created_on.write_text("\n".join(f"{k}: {v}" for k, v in info.items()) + "\n")
        Checkpoints(p).write("project_initialized", [created_on],
                             params={"name": name, "created_by": "headless"})
        data_manager.import_local(p, samples, mode)
        p.state["data_source"] = "local"
        p.state["reference"] = ref
        if library is not None:
            data_manager.declare_bulk(p, list(p.samples), "project spec", ["declared by the client that made the project"])
        p.state["created_by"] = {"interface": "headless", "contract_version": CONTRACT_VERSION,
                                 "client": str(spec.get("client") or "")[:100]}
        p.save()
    finally:
        p.unlock()
    return {"contract_version": CONTRACT_VERSION, "project_dir": str(p.root), "project_id": p.state["project_id"],
            "samples": [{"id": s["id"], "layout": "PAIRED" if s["r2"] else "SINGLE"} for s in samples],
            "reference": {k: v for k, v in ref.items() if k != "package"}}


def describe():
    """What a caller needs to drive the pipeline: versions, steps, decision keys, exit codes, references."""
    from . import __version__, workflow
    from . import config as C
    cat = C.load_catalog()
    return {
        "contract_version": CONTRACT_VERSION, "pipeline_version": __version__,
        "stages": [{"index": i, "key": s.key, "title": s.title, "depends": list(s.depends), "expensive": s.expensive}
                   for i, s in enumerate(workflow.STAGES, 1)],
        "decision_keys": DECISION_KEYS, "implied_by_submission": sorted(IMPLIED_BY_SUBMISSION),
        "exit_codes": {"completed": EXIT_OK, "failed": EXIT_FAILED, "usage": EXIT_USAGE,
                       "awaiting_decision": EXIT_DECISION, "stopped": EXIT_STOPPED, "terminated": EXIT_TERMINATED},
        "config_allowlist": list(CONFIG_ALLOWLIST),
        "organisms": cat["organisms"],
        "packages": {k: {"organism": v["organism"], "source": v["source"], "assembly": v["assembly"],
                         "annotation_release": v["annotation_release"],
                         "approx_download_gb": round(v.get("genome", {}).get("approx_size_gb", 0)
                                                     + v.get("annotation", {}).get("approx_size_gb", 0), 2),
                         "index_approx_size_gb": v.get("index_approx_size_gb"),
                         "variety": v.get("variety"), "genome_size_bp": v.get("genome_size_bp")}
                     for k, v in cat["packages"].items()},
    }
