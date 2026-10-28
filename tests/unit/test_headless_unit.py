"""Headless contract pieces that need no bioinformatics tools: describe, FASTQ validation JSON, spec rejection,
answer checking."""
import gzip
import json
import os
import subprocess
import sys

import pytest

from conftest import ROOT

sys.path.insert(0, str(ROOT / "src"))
from rnaseq_pipeline import headless  # noqa: E402


def cli(*args, cwd=None):
    env = dict(os.environ, PYTHONNOUSERSITE="1", PYTHONPATH=str(ROOT / "src"))
    return subprocess.run([sys.executable, "-m", "rnaseq_pipeline", *args], capture_output=True, text=True,
                          stdin=subprocess.DEVNULL, env=env, cwd=cwd, timeout=120)


def fq(path, n=5, broken=False):
    with gzip.open(path, "wt") as f:
        for i in range(n):
            q = "I" * (9 if broken and i == 2 else 10)
            f.write(f"@r{i}/1\nACGTACGTAC\n+\n{q}\n")


def test_describe_lists_every_decision_key_and_stage():
    r = cli("--describe")
    assert r.returncode == 0
    d = json.loads(r.stdout)
    assert d["contract_version"] == headless.CONTRACT_VERSION
    assert len(d["stages"]) == 15 and d["stages"][0]["key"] == "data_acquired"
    assert set(d["decision_keys"]) == set(headless.DECISION_KEYS)
    assert d["exit_codes"]["awaiting_decision"] == 75


def test_every_keyed_prompt_in_the_source_is_declared():
    """A prompt key used in the code but missing from DECISION_KEYS would fail at run time: catch it here."""
    import re
    used = set()
    for f in (ROOT / "src" / "rnaseq_pipeline").glob("*.py"):
        used |= set(re.findall(r'key="([a-z_]+\.[a-z_]+)"', f.read_text()))
    assert used, "no keyed prompts found"
    assert used - headless.IMPLIED_BY_SUBMISSION <= set(headless.DECISION_KEYS), used - set(headless.DECISION_KEYS)


def test_validate_fastq_json(tmp_path):
    good, bad = tmp_path / "a_R1.fastq.gz", tmp_path / "b_R1.fastq.gz"
    fq(good)
    fq(bad, broken=True)
    r = cli("--validate-fastq", str(good))
    assert r.returncode == 0 and json.loads(r.stdout)["rows"][0]["reads"] == 5
    r = cli("--validate-fastq", str(bad))
    row = json.loads(r.stdout)["rows"][0]
    assert r.returncode == 1 and row["status"] == "FAILED" and row["problem"]


@pytest.mark.parametrize("change,needle", [
    ({"contract_version": 99}, "contract_version"),
    ({"samples": []}, "at least 2 samples"),
    ({"config": {"projects_dir": "/etc"}}, "not allowed"),
    ({"reference": {"kind": "catalog", "package": "nope"}}, "unknown reference package"),
])
def test_create_project_rejects_bad_specs(tmp_path, change, needle):
    a1, b1 = tmp_path / "A_R1.fastq.gz", tmp_path / "B_R1.fastq.gz"
    fq(a1)
    fq(b1)
    spec = {"contract_version": 1, "name": "T", "samples": [{"id": "A", "r1": str(a1)}, {"id": "B", "r1": str(b1)}],
            "reference": {"kind": "catalog", "package": "yeast_ensembl_112"}}
    spec.update(change)
    (tmp_path / "spec.json").write_text(json.dumps(spec))
    r = cli("--projects-dir", str(tmp_path / "projects"), "--create-project", str(tmp_path / "spec.json"))
    assert r.returncode == headless.EXIT_USAGE
    assert needle in json.loads(r.stdout)["error"]["problem"]
    assert not (tmp_path / "projects" / "RNAseq_T").exists()


@pytest.mark.parametrize("kind,value,options,allowed,ok", [
    ("yes_no", True, None, None, True), ("yes_no", "yes", None, None, False),
    ("choose", 1, ["a", "b"], None, True), ("choose", 2, ["a", "b"], None, False),
    ("choose", 3, ["a", "b", "c", "d"], [0, 1, 2], False), ("choose", True, ["a", "b"], None, False),
    ("choose_many", [1, 0, 1], ["a", "b"], None, True), ("choose_many", [], ["a"], None, False),
])
def test_answer_types_are_checked(kind, value, options, allowed, ok):
    if ok:
        headless.Session._check(kind, value, options, allowed)
    else:
        with pytest.raises(headless.ContractError):
            headless.Session._check(kind, value, options, allowed)


def test_invalid_answer_is_asked_again_with_problem(tmp_path):
    key, prompt = "strandedness.select", "Select strandedness"
    opts = ["unstranded", "forward", "reverse"]
    fp = headless.fingerprint("choose", key, prompt, opts, None)
    (tmp_path / "headless").mkdir()
    (tmp_path / "headless" / "decisions.json").write_text(json.dumps(
        {"contract_version": 1, "answers": {key: {"value": 7, "fingerprint": fp}}}))
    s = headless.Session(tmp_path)
    with pytest.raises(headless.DecisionRequired):
        s.answer("choose", key, prompt, options=opts)
    req = json.loads((tmp_path / "headless" / "decision_request.json").read_text())
    assert req["problems"] and "index" in req["problems"][0]
    s.close()


def test_decisions_file_with_unknown_key_is_rejected(tmp_path):
    (tmp_path / "headless").mkdir()
    (tmp_path / "headless" / "decisions.json").write_text(json.dumps(
        {"contract_version": 1, "answers": {"made.up": {"value": True, "fingerprint": "x"}}}))
    with pytest.raises(headless.ContractError):
        headless.Session(tmp_path)
