"""The headless contract at its edges, with the real command: exit codes 2, 75, 76 and 143, damaged input files,
stdout that carries JSON only, repeated calls, and a comparison with a run made through the menus.
Run:  python -m pytest tests/integration/test_headless_contract.py -q
"""
import csv
import json
import os
import shutil
import signal
import subprocess
import time
from pathlib import Path

import pytest

from test_end_to_end import new_project_answers, pytestmark, run_cli  # noqa: F401
from test_headless import LAUNCHER, answer, cli
import make_synthetic

NAMES = ["Ctrl1", "Ctrl2", "Ctrl3", "Treat1", "Treat2", "Treat3"]


def specification(synth, **more):
    return {"contract_version": 1, "name": "Contract", "client": "pytest", "library_type": "bulk",
            "samples": [{"id": n, "r1": str(synth / "fastq" / f"{n}_R1.fastq.gz"),
                         "r2": str(synth / "fastq" / f"{n}_R2.fastq.gz")} for n in NAMES],
            "reference": {"kind": "custom", "fasta": str(synth / "genome.fa"), "gtf": str(synth / "annotation.gtf"),
                          "organism": "Synthetic", "assembly": "SYNTH1", "annotation_release": "synth-v1"},
            "config": {"threads": 2}, **more}


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    work = tmp_path_factory.mktemp("contract")
    make_synthetic.make(work / "synth", pairs_per_sample=40000)
    (work / "user.yaml").write_text(f"reference_store: {work / 'refstore'}\n")
    return work


def create(data, where, **more):
    where.mkdir(parents=True, exist_ok=True)
    (where / "spec.json").write_text(json.dumps(specification(data / "synth", **more)))
    r = cli("--config", str(data / "user.yaml"), "--projects-dir", str(where / "projects"), "--create-project",
            str(where / "spec.json"))
    assert r.returncode == 0, r.stdout + r.stderr
    made = json.loads(r.stdout)                     # nothing but JSON
    return Path(made["project_dir"])


def go(data, project, *more):
    r = cli("--config", str(data / "user.yaml"), "--headless-run", str(project), *more)
    status = project / "headless" / "status.json"
    return r, json.loads(status.read_text()) if status.exists() else None


@pytest.mark.parametrize("text", ["", "{", "[]", '"text"', "{\"contract_version\": 99}", "\x00\x01"])
def test_damaged_specification_is_a_usage_error_in_json(tmp_path, text):
    (tmp_path / "spec.json").write_text(text)
    r = cli("--projects-dir", str(tmp_path / "projects"), "--create-project", str(tmp_path / "spec.json"))
    assert r.returncode == 2, r.stdout + r.stderr
    assert json.loads(r.stdout)["error"]["problem"] and "Traceback" not in r.stderr
    assert not list((tmp_path / "projects").glob("*"))


@pytest.mark.parametrize("text", ["{", "[]", "{\"answers\": []}", "\x00"])
def test_damaged_decisions_are_a_usage_error_and_change_nothing(data, tmp_path, text):
    p = create(data, tmp_path)
    before = (p / "project.json").read_bytes()
    (p / "headless").mkdir(exist_ok=True)
    (p / "headless" / "decisions.json").write_text(text)
    r, _ = go(data, p)
    assert r.returncode == 2 and "Traceback" not in r.stdout + r.stderr, r.stdout + r.stderr
    assert [f.stem for f in (p / "checkpoints").glob("*.json")] == ["project_initialized"]
    assert (p / "project.json").read_bytes() == before


def test_specification_with_wrong_parts_is_refused(data, tmp_path):
    """Every case ends with exit code 2, one JSON error and no project folder."""
    r1 = str(data / "synth" / "fastq" / "Ctrl1_R1.fastq.gz")
    other = str(data / "synth" / "fastq" / "Ctrl2_R1.fastq.gz")
    cases = {"samples_text": {"samples": ["x", "y"]}, "config_list": {"config": ["alpha"]}, "reference_text": {"reference": "x"},
             "file_number": {"samples": [{"id": "a", "r1": 5}, {"id": "b", "r1": 6}]}, "mode": {"import_mode": "move"},
             "package_list": {"reference": {"kind": "catalog", "package": ["x"]}},
             "one_file_two_samples": {"samples": [{"id": "a", "r1": r1}, {"id": "b", "r1": r1}]},
             "one_file_both_mates": {"samples": [{"id": "a", "r1": r1, "r2": r1}, {"id": "b", "r1": other, "r2": other}]}}
    for name, change in cases.items():
        (tmp_path / "spec.json").write_text(json.dumps(specification(data / "synth", **change)))
        r = cli("--projects-dir", str(tmp_path / "projects"), "--create-project", str(tmp_path / "spec.json"))
        assert r.returncode == 2 and "Traceback" not in r.stderr, (name, r.stdout, r.stderr)
        problem = json.loads(r.stdout)["error"]["problem"]
        assert problem and ("used twice" in problem) == name.startswith("one_file"), (name, problem)
        assert not list((tmp_path / "projects").glob("*")), name


def test_a_copied_file_never_counts_as_another_replicate(data, tmp_path):
    """Two of three 'replicates' are the same reads under another file name."""
    reads = tmp_path / "reads"
    reads.mkdir()
    for mate in ("R1", "R2"):
        shutil.copy(data / "synth" / "fastq" / f"Ctrl1_{mate}.fastq.gz", reads / f"Repeat_{mate}.fastq.gz")
    spec = specification(data / "synth")
    spec["samples"][1].update(r1=str(reads / "Repeat_R1.fastq.gz"), r2=str(reads / "Repeat_R2.fastq.gz"))
    p = create(data, tmp_path, samples=spec["samples"])
    r, status = go(data, p)
    assert r.returncode == 1 and status["stage"] == "fastq_verified", (r.stdout[-1500:], status)
    text = json.dumps(status)
    assert "used more than once" in text and "Ctrl1 (R1) = Ctrl2 (R1)" in text
    assert not (p / "checkpoints" / "fastq_verified.json").exists()


def test_folder_that_is_no_project(tmp_path):
    r = cli("--headless-run", str(tmp_path / "missing"))
    assert r.returncode in (1, 2) and "Traceback" not in r.stdout + r.stderr
    assert not (tmp_path / "missing").exists()


def test_question_repeated_calls_and_a_recorded_stop(data, tmp_path):
    p = create(data, tmp_path)
    r, first = go(data, p)
    assert r.returncode == 75 and first["decision_request"]["key"] == "quality_gate.trimming"
    stamp = (p / "checkpoints" / "data_acquired.json").stat().st_mtime_ns
    r, again = go(data, p)                                    # asked again: the same question, nothing repeated
    assert r.returncode == 75 and again["decision_request"]["fingerprint"] == first["decision_request"]["fingerprint"]
    assert (p / "checkpoints" / "data_acquired.json").stat().st_mtime_ns == stamp
    request = again["decision_request"]
    stop = next(i for i, x in enumerate(request["options"]) if "stop" in str(x).lower())
    answer(p, request, stop)
    r, status = go(data, p)
    assert r.returncode == 76 and status["state"] == "stopped" and status["exit_code"] == 76
    assert not (p / "checkpoints" / "quality_assessed.json").exists()


def test_sigterm_ends_with_143_and_the_next_run_continues(data, tmp_path):
    p = create(data, tmp_path)
    run = subprocess.Popen([str(LAUNCHER), "--config", str(data / "user.yaml"), "--headless-run", str(p)],
                           stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                           start_new_session=True, env=dict(os.environ, PYTHONNOUSERSITE="1"))
    until = time.monotonic() + 120
    while not (p / "checkpoints" / "data_acquired.json").exists():        # it is at work on step 2 or 3
        assert run.poll() is None and time.monotonic() < until
        time.sleep(0.05)
    assert not (p / "headless" / "status.json").exists()                   # no outcome is reported while it runs
    os.killpg(run.pid, signal.SIGTERM)
    assert run.wait(60) == 143
    assert json.loads((p / "headless" / "status.json").read_text())["state"] == "terminated"
    r, status = go(data, p)
    assert r.returncode == 75 and status["decision_request"]["key"] == "quality_gate.trimming"


def rows(path, key):
    with open(path) as f:
        return {r[key]: r for r in csv.DictReader(f, delimiter="\t")}


def test_menus_and_json_give_the_same_results(data, tmp_path):
    """The same reads, reference and decisions, once typed into the menus and once given as JSON."""
    typed = run_cli(["--config", str(data / "user.yaml"), "--projects-dir", str(tmp_path / "menu")],
                    new_project_answers("Menu", tmp_path / "menu", data / "synth" / "fastq", data / "synth" / "genome.fa",
                                        data / "synth" / "annotation.gtf"))
    assert typed.returncode == 0, typed.stdout[-3000:]
    a = tmp_path / "menu" / "RNAseq_Menu"
    decided = json.loads((a / "counts" / "design.json").read_text())
    trim = json.loads((a / "project.json").read_text())["qc_decision"]["decision"]
    b = create(data, tmp_path / "json")
    for _ in range(8):
        r, status = go(data, b)
        if r.returncode != 75:
            break
        q = status["decision_request"]
        if q["key"] == "quality_gate.trimming":
            answer(b, q, q["options"].index("Run fastp" if trim == "trim" else "Skip trimming"))
        elif q["key"] == "strandedness.accept_inferred":
            answer(b, q, True)
        elif q["key"] == "design.confirm":
            answer(b, q, {"columns": ["condition"], "formula": decided["formula"], "reference": "Control",
                          "rows": {n: {"condition": "Control" if n.startswith("Ctrl") else "Treatment"} for n in NAMES}})
        else:
            pytest.fail(q["key"])
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-2000:]
    counts = [x / "counts" / "gene_count_matrix.tsv" for x in (a, b)]
    assert counts[0].read_bytes() == counts[1].read_bytes()
    full = [next(x.glob("results/deseq2/*/full_results.tsv")) for x in (a, b)]
    assert full[0].parent.name == full[1].parent.name
    one, two = (rows(f, "gene_id") for f in full)
    assert one == two and len(one) > 50
