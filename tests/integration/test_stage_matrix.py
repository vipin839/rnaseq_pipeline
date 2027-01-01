"""Every external program fails, claims success without a result, or is stopped, in the real program with real data.
Afterwards the step is repeated and the final results must be the same as without the trouble.
Every step without an external program is run again on request."""
import fcntl
import json
import os
import shutil
from pathlib import Path

import pytest

from conftest import RSCRIPT
from rnaseq_pipeline import config as C
from test_end_to_end import _copy_project, _drive_cli, _status_after, new_project_answers, pytestmark, run_cli  # noqa: F401
import make_synthetic

RESULTS = ("counts/gene_count_matrix.tsv", "results/deseq2/condition_Treatment_vs_Control/full_results.tsv")
# program, words that must be in its command, number and key of the step
PROGRAMS = [("fastqc", "", 3, "raw_qc_completed"), ("multiqc", "", 3, "raw_qc_completed"),
            ("fastp", "", 5, "trimming_completed"), ("hisat2-build", "", 6, "reference_ready"),
            ("hisat2", " -x ", 7, "alignment_completed"), ("samtools", " sort ", 7, "alignment_completed"),
            ("samtools", " flagstat ", 8, "bam_qc_completed"), ("infer_experiment.py", "", 9, "strandedness_determined"),
            ("stringtie", "", 10, "stringtie_completed"), ("featureCounts", "", 11, "featurecounts_completed"),
            ("Rscript", "deseq2_pipeline.R", 14, "deseq2_completed")]
KEYS = ["data_acquired", "fastq_verified", "raw_qc_completed", "quality_assessed", "trimming_completed", "reference_ready",
        "alignment_completed", "bam_qc_completed", "strandedness_determined", "stringtie_completed",
        "featurecounts_completed", "count_matrix_completed", "design_confirmed", "deseq2_completed", "report_generated"]


@pytest.fixture(scope="module")
def project(tmp_path_factory):
    """The finished project, made once for all test processes; every test works on its own copy."""
    base = tmp_path_factory.getbasetemp()
    work = (base.parent if os.environ.get("PYTEST_XDIST_WORKER") else base) / "stage_matrix"
    work.mkdir(exist_ok=True)
    cfg = work / "user.yaml"
    with open(work / "lock", "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not (work / "ready").exists():
            make_synthetic.make(work / "synth", pairs_per_sample=40000)
            cfg.write_text(f"reference_store: {work / 'refstore'}\n")
            r = run_cli(["--config", str(cfg), "--projects-dir", str(work / "projects")],
                        new_project_answers("E2E", work / "projects", work / "synth" / "fastq", work / "synth" / "genome.fa",
                                            work / "synth" / "annotation.gtf"))
            assert r.returncode == 0, r.stdout[-4000:] + r.stderr[-2000:]
            (work / "ready").touch()
    return work / "projects" / "RNAseq_E2E", None, cfg


class Bench:
    """A copy of the finished project and an installation in which one program can be told to misbehave."""

    def __init__(self, finished, tmp_path, program=None, when=""):
        self.original, _, self.cfg = finished
        self.p = _copy_project(self.original, tmp_path)
        self.mode, self.started, self.tmp = tmp_path / "mode", tmp_path / "started", tmp_path
        self.store = tmp_path / "refstore"
        if program == "hisat2-build":                      # its own copy of the shared references
            shutil.copytree(self.cfg.parent / "refstore", self.store, symlinks=True)
            r = run_cli(["--project", str(self.p), "--relink", str(self.cfg.parent / "refstore"), str(self.store), "--yes"], [])
            assert r.returncode == 0, r.stdout[-2000:]
        root = tmp_path / "conda"
        for env, real in (("rnaseq-tools", Path(shutil.which("hisat2")).parent), ("rnaseq-r", RSCRIPT.parent)):
            (root / "envs" / env / "conda-meta").mkdir(parents=True)
            folder = root / "envs" / env / "bin"
            folder.mkdir()
            for f in real.iterdir():
                if f.name != program:
                    (folder / f.name).symlink_to(f)
                    continue
                (folder / program).write_text(f"""#!/bin/sh
case " $* " in *" --version "*|*" -v "*|*" --validate-only "*) exec "{f}" "$@";; *"{when}"*) ;; *) exec "{f}" "$@";; esac
case "$(cat "{self.mode}" 2>/dev/null)" in
  fail) echo "simulated failure" >&2; exit 3;;
  silent) exit 0;;
  hang) echo $$ > "{self.started}.new"; mv "{self.started}.new" "{self.started}"; exec sleep 97.31;;
  crash) rm "{self.mode}"; kill -9 $PPID; exit 1;;
esac
exec "{f}" "$@"
""")
                (folder / program).chmod(0o755)
        cfg = C.load_yaml(self.p / "config" / "project_config.yaml")
        C.set_value(cfg, "environment.conda_root", str(root))
        C.save_yaml(cfg, self.p / "config" / "project_config.yaml")

    def visit(self, choice, step=None, mode=None):
        """Open the project, choose once in its menu, answer everything as a user who agrees, leave."""
        self.started.unlink(missing_ok=True)
        for index in self.store.rglob("genome.1.ht2*"):     # a good index would be kept, and nothing would be built
            index.write_bytes(b"damaged")
        self.mode.write_text(mode or "")
        seen = {"menu": 0, "stop": False}
        groups = [("Ctrl", "Control"), ("Treat", "Treatment")]      # asked for again when the sample list has changed
        design = [x for text, group in groups for x in ("2", text, group)] + ["7"]

        def answer(text):
            if text.endswith(("[Y/n]: ", "[y/N]: ")):
                return "y"
            if "PROJECT:" in text:
                seen["menu"] += 1
                return choice if seen["menu"] == 1 else "10"
            if "Validate and CONFIRM" in text:
                return design.pop(0) if "(not set)" in text else "8"
            if "Text to match" in text or "Condition to assign" in text:
                return design.pop(0)
            if "Select strandedness" in text:             # no evidence: the program asks instead of guessing
                seen["stop"] = True
                return "99"
            if step and "\nStage\n" in text:
                return str(step)
            return "1"
        env = dict(os.environ, PYTHONNOUSERSITE="1")
        return _drive_cli(["--config", str(self.cfg), "--project", str(self.p)], answer, env, timeout=600,
                          kill_when=lambda: seen["stop"] or (mode == "hang" and self.started.exists()))

    def status(self, name):
        return _status_after(self.p, self.tmp / name, lambda _: None)

    def same_results(self):
        return [r for r in RESULTS if (self.p / r).read_bytes() != (self.original / r).read_bytes()] == []

    def records(self, keys):
        return {k: (self.p / "checkpoints" / f"{k}.json").read_bytes() for k in keys}


def _verdicts(root):
    from rnaseq_pipeline import environment_manager, system_check, workflow
    from rnaseq_pipeline.project import Project
    p = Project.open(root)
    envs = environment_manager.Environments(p.config())
    envs.activate()
    ctx = workflow.Context(p, p.config(), envs, system_check.collect(p.root))
    memo = {}
    return {st.key: workflow.stage_status(ctx, st, memo=memo)[0] for st in workflow.STAGES}


def _alive(pid):
    try:
        return "sleep" in Path(f"/proc/{pid}/cmdline").read_text()
    except OSError:
        return False


@pytest.mark.parametrize("key", KEYS)
def test_missing_or_damaged_result_is_never_accepted(project, tmp_path, key):  # noqa: F811
    """Whatever a step recorded as its result: if a file is missing, cut short or changed at equal length, the step is
    not valid any more, the steps before it still are."""
    b = Bench(project, tmp_path, "hisat2-build" if key == "reference_ready" else None)
    record = json.loads((b.p / "checkpoints" / f"{key}.json").read_text())
    files = [f for f in (b.p / x["path"] for x in record["outputs"])
             if f.is_file() and f.stat().st_size > 1]
    if key == "data_acquired":                             # the reads themselves; they are linked, so use a copy
        files = [f for f in files if f.name.endswith(".gz")] or files
    assert files, record["outputs"]
    target = files[0]
    assert tmp_path in target.parents, f"{target} is shared with other tests"
    good = target.read_bytes()
    middle = len(good) // 2
    for name, bad in (("missing", None), ("short", good[:middle]), ("changed", good[:middle] + bytes([good[middle] ^ 1])
                                                                    + good[middle + 1:])):
        target.unlink()
        if bad is not None:
            target.write_bytes(bad)
        assert _verdicts(b.p)[key] != "VALID", (name, target)
        target.unlink(missing_ok=True)
        target.write_bytes(good)
    now = _verdicts(b.p)
    assert all(v == "VALID" for v in now.values()), now


@pytest.mark.parametrize("program,when,step,key", PROGRAMS, ids=[f"{p}{w.strip()}" for p, w, _, _ in PROGRAMS])
def test_failing_silent_and_interrupted_program(project, tmp_path, program, when, step, key):  # noqa: F811
    b = Bench(project, tmp_path, program, when)
    before = b.records(KEYS)
    for mode in ("fail", "silent", "hang"):
        code, out = b.visit("2", step, mode)
        if mode == "hang":
            assert code == 143 and "stopped by SIGTERM" in out, out[-2500:]
            assert not _alive(int(b.started.read_text()))                          # the program was stopped with it
        else:
            assert "STATUS: FAILED" in out or "could not be automatically established" in out, (mode, out[-2500:])
            assert "Traceback" not in out, out[-2500:]
        assert "SUCCESS" not in out, (mode, out[-2500:])
        now = b.p / "checkpoints" / f"{key}.json"          # the bad result was never recorded as good
        assert not now.exists() or now.read_bytes() == before[key], mode
        assert b.records(KEYS[:step - 1]) == {k: before[k] for k in KEYS[:step - 1]}, mode
    code, out = b.visit("2", step)
    assert code == 0 and "STATUS: FAILED" not in out, out[-2500:]
    status, why = b.status("end")
    assert all(v == "VALID" for v in status.values()), why
    assert b.same_results()
    assert b.records(KEYS[:step - 1]) == {k: before[k] for k in KEYS[:step - 1]}      # earlier work was left alone


@pytest.mark.parametrize("step", [1, 2, 4, 12, 13, 15], ids=lambda n: KEYS[n - 1])
def test_step_without_a_program_is_run_again_on_request(project, tmp_path, step):  # noqa: F811
    b = Bench(project, tmp_path)
    before = b.records(KEYS)
    code, out = b.visit("2", step)
    assert code == 0 and f"STEP {step}: " in out and "SUCCESS" in out, out[-2500:]
    after = b.records(KEYS)
    assert after[KEYS[step - 1]] != before[KEYS[step - 1]]
    assert all(after[k] == before[k] for k in KEYS[:step - 1])
    status, why = b.status("end")
    assert all(v == "VALID" for v in status.values()), why
    assert b.same_results()
    run = max((b.p / "runs").glob("*/run.json"), key=lambda f: json.loads(f.read_text())["started_at"])
    assert json.loads(run.read_text())["forced_steps"] == [KEYS[step - 1]]


def test_exchanged_reads_with_equal_totals_reach_every_result(project, tmp_path):  # noqa: F811
    """The reads of two samples are exchanged: same number, same lengths, so the reports of step 2 and of the quality
    decision stay the same, letter for letter. The new counts must be the old ones with the two columns exchanged."""
    b = Bench(project, tmp_path)
    own = tmp_path / "reads"
    links = {}
    for link in (b.p / "data" / "fastq").glob("*.fastq.gz"):
        links[link.name] = link.resolve()
    own.mkdir()
    for name in links:
        other = name.replace("Ctrl3", "X").replace("Treat3", "Ctrl3").replace("X", "Treat3")
        (b.p / "data" / "fastq" / name).unlink()
        shutil.copy(links[other], own / name)
        (b.p / "data" / "fastq" / name).symlink_to(own / name)
    code, out = b.visit("1")
    assert code == 0, out[-2500:]
    status, why = b.status("end")
    assert all(v == "VALID" for v in status.values()), why

    def table(root):
        lines = [x.split("\t") for x in (root / "counts" / "gene_count_matrix.tsv").read_text().splitlines()]
        return lines[0], {r[0]: dict(zip(lines[0][1:], r[1:])) for r in lines[1:]}
    (head, old), (now, new) = table(b.original), table(b.p)
    swapped = {"Ctrl3": "Treat3", "Treat3": "Ctrl3"}
    assert now == head and old != new
    assert new == {g: {s: row[swapped.get(s, s)] for s in row} for g, row in old.items()}


def test_sample_left_out_and_taken_back(project, tmp_path):  # noqa: F811
    """Without one sample everything that combines samples is made again and nothing shows it any more; taken back, the
    results are the first ones, and no sample was aligned a second time."""
    from rnaseq_pipeline.project import Project
    b = Bench(project, tmp_path)

    def alignments():
        return sum('"hisat2' in x and " -x " in x for x in (b.p / "logs" / "commands.jsonl").read_text().splitlines())
    start = alignments()
    for status in ("EXCLUDED", None):
        p = Project.open(b.p)
        if status:
            before = p.samples["Treat2"].get("status")
            p.samples["Treat2"].update(status="EXCLUDED", fail_reason="excluded by user")
        else:
            p.samples["Treat2"].update(status=before, fail_reason=None)
        p.save()
        code, out = b.visit("1")
        assert code == 0, out[-2500:]
        verdicts, why = b.status(f"after_{status}")
        assert all(v == "VALID" for v in verdicts.values()), why
        shown = {f: "Treat2" in (b.p / f).read_text() for f in
                 ("counts/gene_count_matrix.tsv", "counts/sample_metadata.tsv", "results/deseq2/normalized_counts.tsv")}
        assert set(shown.values()) == {status is None}, shown
        if status:
            assert not b.same_results()
    assert b.same_results() and alignments() == start


def test_killed_between_sorting_and_indexing(project, tmp_path):  # noqa: F811
    b = Bench(project, tmp_path, "samtools", " index ")
    for f in (b.p / "alignment" / "bam").glob("Ctrl1.*"):
        f.unlink()
    code, out = b.visit("1", mode="crash")
    assert code == -9, out[-2500:]
    status, _ = b.status("killed")
    assert status["alignment_completed"] != "VALID"
    code, out = b.visit("1")
    status, why = b.status("end")
    assert code == 0 and all(v == "VALID" for v in status.values()), why
    assert b.same_results()
    aligned = [json.loads(x)["sample"] for x in (b.p / "logs" / "commands.jsonl").read_text().splitlines()
               if '"hisat2' in x][-1:]
    assert aligned == ["Ctrl1"]
