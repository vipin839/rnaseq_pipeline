"""A record of every analysis run, and a guide to the project folder for people.

runs/<run id>/run.json     what was asked for, what was reused or done again and why, how it ended
runs/<run id>/files/       a copy of the counts, results and report of a complete, verified run (no reads or BAM files)
runs/latest.json           the last complete, verified run; replaced in one step
README.txt, results_index.json, sample_map.tsv      where to find things; written again after every run

When a step gives a new result, the counts, results and report made from the earlier one leave their usual places at
once (they stay in runs/ and superseded/). The usual paths therefore never show a mixture of two analyses.
"""
import csv
import io
import json
import os
import re
import shutil
import uuid
from datetime import datetime, timezone
from pathlib import Path

from . import __version__, ui
from .checkpoint import Checkpoints
from .evidence import digest, write_json, write_text
from .secrets import redacted

SCHEMA = 1
ID_RE = re.compile(r"^\d{8}T\d{6}Z-[0-9a-f]{8}$")
COPIED = ("count_matrix_completed", "design_confirmed", "deseq2_completed", "report_generated")
RETIRED = ("count_matrix_completed", "deseq2_completed", "report_generated")
STATES = ("running", "complete", "stopped", "failed", "interrupted", "waiting")
MAP_COLUMNS = ("sample_id", "original_label", "source", "accession", "layout", "biological_sample", "lane",
               "original_r1", "original_r2", "condition", "other_factors", "status", "reason")
LANE = re.compile(r"_(L\d{3})(?:_|$)")


def new_id():
    return f"{datetime.now(timezone.utc):%Y%m%dT%H%M%SZ}-{uuid.uuid4().hex[:8]}"


def _now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _read(path):
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, ValueError):
        return {}


def latest(project):
    """The record of the last complete, verified run, or {}."""
    run_id = str(_read(project.path("runs", "latest.json")).get("run_id") or "")
    return _read(project.path("runs", run_id, "run.json")) if ID_RE.match(run_id) else {}


def history(project):
    """Records of all runs, newest first. A run whose process ended without a word was interrupted."""
    out = []
    root = project.path("runs")
    for d in root.iterdir() if root.is_dir() else []:
        rec = _read(d / "run.json") if ID_RE.match(d.name) and not d.is_symlink() else {}
        if rec:
            out.append(rec)
    return sorted(out, key=lambda r: (str(r.get("started_at")), str(r.get("run_id"))), reverse=True)


class Attempt:
    """One pass through the pipeline. Nothing is written until a step really starts."""

    def __init__(self, ctx, forced=(), from_stage=None):
        self.ctx, self.project = ctx, ctx.project
        p = self.project
        for rec in history(p):                    # this process holds the project lock, so no other run is active
            if rec.get("status") == "running":
                rec.update(status="interrupted", finished_at=None,
                           note="the program ended without finishing this run")
                write_json(p.path("runs", rec["run_id"], "run.json"), rec)
        self.parent = latest(p)
        state = p.state
        self.record = {
            "schema": SCHEMA, "run_id": new_id(), "project_id": state.get("project_id"), "project": p.name,
            "pipeline_version": __version__, "status": "running", "finished_at": None,
            "started_at": datetime.now(timezone.utc).isoformat(timespec="microseconds"),
            "parent_run": self.parent.get("run_id"), "forced_steps": sorted(forced), "from_step": from_stage,
            "samples_in_order": list(ctx.samples),
            "excluded": {s: r.get("fail_reason") for s, r in p.samples.items() if s not in ctx.samples},
            "reference": {k: (state.get("reference") or {}).get(k) for k in ("id", "label", "assembly",
                                                                            "annotation_release")},
            "settings": redacted(ctx.cfg), "steps": [], "outputs": {}}
        self.started = False
        self.ended = None         # (status, reason) once it is known how the run ended

    def _save(self):
        self.started = True
        write_json(self.project.path("runs", self.record["run_id"], "run.json"), self.record)

    def reused(self, stage):
        self.record["steps"].append({"step": stage.key, "action": "reused"})
        if self.started:
            self._save()

    def begin(self, stage, reason):
        self.record["steps"].append({"step": stage.key, "action": "run", "reason": reason, "status": "running",
                                     "started_at": _now()})
        self._save()

    def end(self, status, detail=None, changed=None):
        step = self.record["steps"][-1]
        step.update(status=status, finished_at=_now())
        if detail:
            step["detail"] = str(detail)[:2000]
        if changed is not None:
            step["result_changed"] = changed
        self._save()

    def finish(self, status, reason=None):
        """Close the record. For 'complete', keep a copy of the results and make this the latest verified run."""
        p, rec = self.project, self.record
        assert status in STATES
        if not self.started and (status != "complete" or self.parent):
            return                                # looked at, nothing done
        rec["decisions"] = {"library": (p.state.get("library_declaration") or {}).get("library"),
                            "trimming": (p.state.get("qc_decision") or {}).get("decision"),
                            "strandedness": (p.state.get("strandedness") or {}).get("value"),
                            "design": {k: (p.state.get("design") or {}).get(k) for k in (
                                "formula", "variable_of_interest", "reference_level", "contrasts", "samples")}}
        if status == "complete":
            rec["outputs"] = self._outputs()
            earlier = self.parent.get("outputs") or {}
            same = {k: v for k, v in rec["outputs"].items() if not k.startswith("reports/")} == \
                {k: v for k, v in earlier.items() if not k.startswith("reports/")}
            holder = self.parent.get("files_in") if same and earlier else None
            rec["same_results_as_parent"] = bool(holder)
            self._keep(rec["outputs"])
            rec["files_in"] = rec["run_id"]
        rec.update(status=status, finished_at=_now())
        if reason:
            rec["reason"] = str(reason)[:2000]
        self._save()
        if status == "complete":
            write_json(p.path("runs", "latest.json"), {"run_id": rec["run_id"], "finished_at": rec["finished_at"]})

    def _outputs(self):
        cp, out = Checkpoints(self.project), {}
        for key in COPIED:
            for o in (cp.read(key) or {}).get("outputs", []):
                if not os.path.isabs(o["path"]) and not o["path"].endswith(".rds"):
                    out[o["path"]] = o["sha256"]
        return dict(sorted(out.items()))

    def _keep(self, outputs):
        """Copy the results of a verified run; the copy appears only when it is complete and identical."""
        p = self.project
        dest = p.path("runs", self.record["run_id"], "files")
        part = dest.with_name("files.part")
        shutil.rmtree(part, ignore_errors=True)
        for rel, sha in outputs.items():
            target = part / rel
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p.abs(rel), target)
            if digest(target) != sha:
                raise OSError(f"{rel} changed while the results were being kept")
        (part / "ABOUT_THIS_COPY.txt").write_text(
            f"Results of run {self.record['run_id']} (started {self.record['started_at'][:19]} UTC), kept for "
            "comparison.\nThe current results of the project are in its folders counts, results and reports. Links "
            "from this\nreport to quality reports and logs do not work here.\n", encoding="utf-8")
        os.replace(part, dest)


def retire(ctx, stage, stages):
    """After `stage` gave a new result: remove the later results made from the old one from their usual places."""
    from .workflow import set_aside
    later, reach = [], {stage.key}
    for s in stages:                              # in order, so every dependency was looked at before
        if reach & set(s.depends):
            reach.add(s.key)
            if s.key in RETIRED:
                later.append(s.key)
    files = []
    for key in later:
        files += [ctx.project.abs(o["path"]) for o in (ctx.cp.read(key) or {}).get("outputs", [])
                  if not os.path.isabs(o["path"])]
    # records of provenance and tools stay where they are; they are written again by the report step
    files = [f for f in dict.fromkeys(files) if f.is_file() and f.relative_to(ctx.project.root).parts[0] in (
        "counts", "results", "reports")]
    if files:
        set_aside(ctx.project, files, f"{stage.title} gave a new result, so the later results are out of date")


# ------------------------------------------------------------------------------------------------ guides for people

def _factors(project):
    """{biological sample: {variable: value}} of the confirmed design."""
    f = project.path("counts", "sample_metadata.tsv")
    try:
        with open(f, encoding="utf-8", newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
    except OSError:
        return {}
    return {next(iter(r.values())): dict(list(r.items())[1:]) for r in rows if r}


def sample_map(project):
    """Text of sample_map.tsv: how every sample of this project relates to the original files and groups."""
    design = project.state.get("design") or {}
    factors, main = _factors(project), design.get("variable_of_interest")
    unit_of = {run: unit for unit, runs in (design.get("sample_runs") or {}).items() for run in runs}
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(MAP_COLUMNS)
    selected = project.state.get("selected_samples")
    for sid, r in project.samples.items():
        orig, meta = r.get("original") or {}, r.get("metadata") or {}
        f = dict(factors.get(unit_of.get(sid, sid)) or {})
        label = r.get("original_label") or meta.get("sample_title") or \
            (Path(orig["r1"]).name if orig.get("r1") else r.get("accession") or sid)
        lane = LANE.search(Path(orig.get("r1") or "").name)
        status = r.get("status") or "OK"
        if status == "OK" and selected is not None and sid not in selected:
            status = "NOT SELECTED"
        condition = f.pop(main, "") if main else ""
        row = [sid, label, r.get("source"), r.get("accession"), r.get("layout"), r.get("bio_unit") or sid,
               lane.group(1) if lane else "", Path(orig.get("r1") or "").name, Path(orig.get("r2") or "").name,
               condition, "; ".join(f"{k}={v}" for k, v in f.items()), status, r.get("fail_reason")]
        w.writerow(["" if x is None else re.sub(r"[\t\r\n]+", " ", str(x)) for x in row])
    return buf.getvalue()


def index(project):
    """What exists now, with the meaning of every comparison stated (never to be guessed from a file name)."""
    cp, state = Checkpoints(project), project.state
    design = state.get("design") or {}
    last = latest(project)

    def present(*parts):
        f = project.path(*parts)
        return "/".join(parts) if f.exists() else None
    comparisons = []
    var = design.get("variable_of_interest")
    for num, den in design.get("contrasts") or []:
        name = f"{var}_{num}_vs_{den}"
        if present("results", "deseq2", name):
            comparisons.append({
                "name": name, "variable": var, "numerator": num, "denominator": den,
                "meaning": f"positive log2 fold change = higher in {num} than in {den}",
                "all_genes": f"results/deseq2/{name}/full_results.tsv",
                "significant": f"results/deseq2/{name}/significant_results.tsv",
                "plots": f"results/plots/{name}"})
    return {"schema": SCHEMA, "project": project.name, "project_id": state.get("project_id"),
            "written_at": _now(), "latest_complete_run": last.get("run_id"),
            "finished": bool(last) and all(cp.exists(k) for k in RETIRED) and bool(
                present("reports", "final_pipeline_report.html")),
            "report": present("reports", "final_pipeline_report.html"),
            "counts": present("counts", "gene_count_matrix.tsv"),
            "normalized_counts": present("results", "deseq2", "normalized_counts.tsv"),
            "design": present("counts", "design.json"), "sample_groups": present("counts", "sample_metadata.tsv"),
            "sample_map": "sample_map.tsv", "comparisons": comparisons,
            "quality_reports": [x for x in ("qc/multiqc_raw/multiqc_report.html",
                                            "qc/multiqc_trimmed/multiqc_report.html") if project.path(x).exists()],
            "methods_and_versions": present("pipeline_manifest", "manifest.json"),
            "failed_samples": {s: r.get("fail_reason") for s, r in project.samples.items()
                               if r.get("status") == "FAILED"},
            "runs": [{k: r.get(k) for k in ("run_id", "status", "started_at", "finished_at", "parent_run", "reason")}
                     for r in history(project)[:50]]}


def write_guides(project):
    """README.txt, results_index.json and sample_map.tsv. Convenience files: a failure here never fails a run."""
    try:
        data = index(project)
        write_text(project.path("sample_map.tsv"), sample_map(project))
        write_json(project.path("results_index.json"), data)
        write_text(project.path("README.txt"), readme(project, data))
    except OSError as e:
        ui.warn(f"the guide to the project folder could not be written: {e}")


def readme(project, d):
    def line(label, path):
        return f"  {label:<28}{path}" if path else f"  {label:<28}(not made yet)"
    out = [f"RNA-seq project: {project.name}", "=" * (17 + len(project.name)), ""]
    if d["finished"]:
        out += [f"The analysis is complete (run {d['latest_complete_run']}).", ""]
    else:
        out += ["The analysis is not complete. Continue it with:",
                f"  rnaseq-pipeline --project '{project.root}'", ""]
        if d["latest_complete_run"]:
            out += ["Results of the last complete analysis are kept in:",
                    f"  runs/{d['latest_complete_run']}/files", "They belong to earlier data, settings or groups.", ""]
    out += ["START HERE", line("Report (open in a browser)", d["report"]), line("Counts per gene", d["counts"]),
            line("Normalized counts", d["normalized_counts"]), line("Groups of the samples", d["sample_groups"]),
            line("Samples and original files", d["sample_map"]),
            line("Software, settings, methods", d["methods_and_versions"]), "", "COMPARISONS"]
    for c in d["comparisons"]:
        out += [f"  {c['name']}: {c['meaning']}", f"      all genes      {c['all_genes']}",
                f"      significant    {c['significant']}", f"      plots          {c['plots']}"]
    out += [] if d["comparisons"] else ["  (none yet)"]
    if d["failed_samples"]:
        out += ["", "SAMPLES THAT FAILED", *[f"  {s}: {why}" for s, why in d["failed_samples"].items()]]
    out += ["", "FOLDERS", "  data             reads (links to your original files, which are never changed)",
            "  qc               quality reports", "  alignment        aligned reads (BAM) and their statistics",
            "  counts           counts per gene and the experimental design",
            "  results          DESeq2 tables and plots", "  reports          the report",
            "  runs             a record of every run, with the results of complete ones",
            "  superseded       earlier files that were replaced; can be removed (project menu, clean up)",
            "  pipeline_manifest  versions, checksums, settings", "  logs             logs of every program",
            "  checkpoints, temp, config   used by the program; do not edit", ""]
    return "\n".join(out)
