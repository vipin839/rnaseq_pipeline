"""Headless contract, end to end: project creation from a JSON spec, runs that stop at every scientific decision,
answers recorded by the caller, resume, and the final results/manifest. Uses the synthetic dataset with known truth.
Run:  ~/miniforge3/envs/rnaseq-tools/bin/python -m pytest tests/integration/test_headless.py -q
"""
import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import RSCRIPT, ROOT, have

sys.path.insert(0, str(ROOT / "tests" / "data"))
import make_synthetic  # noqa: E402

pytestmark = pytest.mark.skipif(
    not have("fastqc", "hisat2", "samtools", "featureCounts", "stringtie", "fastp", "multiqc")
    or RSCRIPT is None,
    reason="bioinformatics tools / R env not installed")

LAUNCHER = ROOT / "rnaseq_pipeline"


def cli(*args, timeout=1800):
    env = dict(os.environ, PYTHONNOUSERSITE="1")
    return subprocess.run([str(LAUNCHER), *args], stdin=subprocess.DEVNULL, capture_output=True, text=True,
                          timeout=timeout, env=env)


def answer(project, request, value, by="test@example.org"):
    path = project / "headless" / "decisions.json"
    data = json.loads(path.read_text()) if path.exists() else {"contract_version": 1, "answers": {}}
    data["answers"][request["key"]] = {"value": value, "fingerprint": request["fingerprint"],
                                       "answered_by": by, "answered_at": "2026-10-28T00:00:00+00:00"}
    path.write_text(json.dumps(data))


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    synth = tmp_path_factory.mktemp("synth")
    make_synthetic.make(synth, pairs_per_sample=40000)
    work = tmp_path_factory.mktemp("work")
    cfg = work / "override.yaml"
    cfg.write_text(f"reference_store: {work / 'refstore'}\n")
    names = ["Ctrl1", "Ctrl2", "Ctrl3", "Treat1", "Treat2", "Treat3"]
    spec = {"contract_version": 1, "name": "Headless", "client": "pytest",
            "samples": [{"id": n, "r1": str(synth / "fastq" / f"{n}_R1.fastq.gz"),
                         "r2": str(synth / "fastq" / f"{n}_R2.fastq.gz")} for n in names],
            "reference": {"kind": "custom", "fasta": str(synth / "genome.fa"), "gtf": str(synth / "annotation.gtf"),
                          "organism": "Synthetic", "assembly": "SYNTH1", "annotation_release": "synth-v1"},
            "config": {"threads": 2}}
    (work / "spec.json").write_text(json.dumps(spec))
    r = cli("--config", str(cfg), "--projects-dir", str(work / "projects"), "--create-project",
            str(work / "spec.json"))
    assert r.returncode == 0, r.stdout + r.stderr
    created = json.loads(r.stdout)
    project = Path(created["project_dir"])

    asked, codes = [], []
    design_attempts = 0
    for _ in range(12):
        r = cli("--config", str(cfg), "--headless-run", str(project))
        codes.append(r.returncode)
        status = json.loads((project / "headless" / "status.json").read_text())
        if r.returncode != 75:
            break
        req = status["decision_request"]
        asked.append(req["key"])
        if req["key"] == "library.confirm_bulk":                     # a spec without library_type, as older clients send
            assert req["kind"] == "yes_no" and len(req["extra"]["samples"]) == 6
            answer(project, req, True)
        elif req["key"] == "quality_gate.trimming":
            answer(project, req, 0)                                  # accept the recommendation
        elif req["key"] == "strandedness.accept_inferred":
            answer(project, req, True)
        elif req["key"] == "design.confirm":
            design_attempts += 1
            rows = {s: {"condition": "Control" if s.startswith("Ctrl") else "Treatment"}
                    for s in req["extra"]["samples"]}
            if design_attempts == 1:                                 # no reference level: must be rejected
                answer(project, req, {"columns": ["condition"], "rows": rows, "formula": "~ condition"})
            else:
                answer(project, req, {"columns": ["condition"], "rows": rows, "formula": "~ condition",
                                      "reference": "Control"})
        else:
            pytest.fail(f"unexpected decision {req['key']}: {req['prompt']}")
    return {"project": project, "created": created, "asked": asked, "codes": codes, "status": status,
            "cfg": cfg, "last": r}


def test_project_created_from_spec(run):
    c = run["created"]
    assert c["contract_version"] == 1
    assert [s["id"] for s in c["samples"]] == ["Ctrl1", "Ctrl2", "Ctrl3", "Treat1", "Treat2", "Treat3"]
    assert all(s["layout"] == "PAIRED" for s in c["samples"])


def test_every_scientific_decision_was_asked_not_guessed(run):
    assert run["asked"][:2] == ["library.confirm_bulk", "quality_gate.trimming"]
    assert "strandedness.accept_inferred" in run["asked"]
    # the invalid design (no reference level) was asked again instead of being completed automatically
    assert run["asked"].count("design.confirm") == 2
    assert run["codes"][-1] == 0, run["last"].stdout[-3000:]
    assert run["status"]["state"] == "completed"


def test_design_problem_reported_back(run):
    events = [json.loads(x) for x in (run["project"] / "headless" / "events.jsonl").read_text().splitlines()]
    req = [e for e in events if e["type"] == "decision_required" and e["key"] == "design.confirm"]
    assert len(req) == 2


def test_all_stages_completed_once(run):
    p = run["project"]
    events = [json.loads(x) for x in (p / "headless" / "events.jsonl").read_text().splitlines()]
    completed = [e["key"] for e in events if e["type"] == "stage_completed"]
    assert len(completed) == len(set(completed)) == 15, completed
    for st in ["data_acquired", "quality_assessed", "strandedness_determined", "design_confirmed",
               "deseq2_completed", "report_generated"]:
        assert (p / "checkpoints" / f"{st}.json").exists(), st


def test_decisions_in_provenance_manifest(run):
    p = run["project"]
    man = json.loads((p / "pipeline_manifest" / "manifest.json").read_text())
    keys = [d["key"] for d in man["headless_decisions"]]
    assert {"quality_gate.trimming", "strandedness.accept_inferred", "design.confirm", "deseq2.proceed"} <= set(keys)
    implied = [d for d in man["headless_decisions"] if d["implied_by_submission"]]
    assert [d["key"] for d in implied] == ["deseq2.proceed"]
    assert all(d["answered_by"] == "test@example.org" for d in man["headless_decisions"] if not d["implied_by_submission"])


def test_known_truth_recovered(run):
    """GENE0001-0008 are 4x up and GENE0009-0016 4x down in Treat (tests/data/make_synthetic.py)."""
    res_file = run["project"] / "results" / "deseq2" / "condition_Treatment_vs_Control" / "full_results.tsv"
    with open(res_file) as f:
        rows = {r["gene_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    up = [g for g in (f"GENE{i:04d}" for i in range(1, 9)) if g in rows and float(rows[g]["log2FoldChange"]) > 1]
    down = [g for g in (f"GENE{i:04d}" for i in range(9, 17)) if g in rows and float(rows[g]["log2FoldChange"]) < -1]
    assert len(up) >= 6 and len(down) >= 6, (up, down)


def test_rerun_of_completed_project_is_a_no_op(run):
    r = cli("--config", str(run["cfg"]), "--headless-run", str(run["project"]))
    assert r.returncode == 0
    status = json.loads((run["project"] / "headless" / "status.json").read_text())
    assert status["state"] == "completed"


def test_stale_answer_is_not_applied(tmp_path):
    """An answer recorded for a different question (other fingerprint) must not be used."""
    sys.path.insert(0, str(ROOT / "src"))
    from rnaseq_pipeline import headless
    (tmp_path / "headless").mkdir()
    (tmp_path / "headless" / "decisions.json").write_text(json.dumps({"contract_version": 1, "answers": {
        "strandedness.accept_inferred": {"value": True, "fingerprint": "0" * 32}}}))
    s = headless.Session(tmp_path)
    with pytest.raises(headless.DecisionRequired):
        s.answer("yes_no", "strandedness.accept_inferred", "Use 'reverse' strandedness?")
    req = json.loads((tmp_path / "headless" / "decision_request.json").read_text())
    assert req["stale_answer"] is True
    s.close()


def test_unkeyed_prompt_is_a_contract_error(tmp_path):
    sys.path.insert(0, str(ROOT / "src"))
    from rnaseq_pipeline import headless
    s = headless.Session(tmp_path)
    with pytest.raises(headless.ContractError):
        s.answer("yes_no", None, "Some new question?")
    s.close()
