"""F16: competing processes, full disks, read-only folders, broken links and interrupted writes."""
import json
import os
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

import rnaseq_pipeline
from rnaseq_pipeline import PipelineError, headless, storage
from rnaseq_pipeline.checkpoint import Checkpoints
from rnaseq_pipeline.project import Project

SRC = str(Path(rnaseq_pipeline.__file__).parents[1])


def python(code, *args, **kw):
    return subprocess.run([sys.executable, "-c", textwrap.dedent(code), *map(str, args)], text=True,
                          capture_output=True, timeout=60, env=dict(os.environ, PYTHONPATH=SRC), cwd="/", **kw)


@pytest.fixture
def project(tmp_path):
    return Project.create("locks", tmp_path)


def test_second_headless_run_does_not_touch_the_files_of_the_first(project):
    """The first run is waiting for a decision; a second one started by mistake must leave its request alone."""
    first = headless.Session(project.root)
    with pytest.raises(headless.DecisionRequired):
        first.answer("yes_no", "quality_gate.trimming", "Trim?")
    first.finish("awaiting_decision", 75)
    before = {f.name: f.read_bytes() for f in first.dir.iterdir()}
    project.lock()
    r = python("import sys; from rnaseq_pipeline.cli import main; sys.exit(main(['--headless-run', sys.argv[1]]))",
               project.root)
    project.unlock()
    first.close()
    assert r.returncode == headless.EXIT_FAILED and "already open" in r.stdout + r.stderr
    assert {f.name: f.read_bytes() for f in first.dir.iterdir()} == before


def test_killed_run_leaves_no_status_of_the_run_before(project):
    s = headless.Session(project.root)
    s.finish("completed", 0)
    s.close()
    headless.Session(project.root).close()          # a new run starts and is killed before it can report
    assert not (project.root / "headless" / "status.json").exists()


def test_simultaneous_opens_have_one_winner_and_a_named_owner(project):
    code = """
        import sys, time
        from rnaseq_pipeline import PipelineError
        from rnaseq_pipeline.project import Project
        p = Project.open(sys.argv[1])
        while time.time() < float(sys.argv[2]): pass
        try:
            p.lock(); print("won", flush=True); time.sleep(2)
        except PipelineError as e: print("lost", e)
    """
    import time
    start = time.time() + 1.5
    procs = [subprocess.Popen([sys.executable, "-c", textwrap.dedent(code), str(project.root), str(start)], text=True,
                              stdout=subprocess.PIPE, env=dict(os.environ, PYTHONPATH=SRC), cwd="/") for _ in range(6)]
    out = [p.communicate(timeout=60)[0] for p in procs]
    winner = [p.pid for p, o in zip(procs, out) if o.startswith("won")]
    assert len(winner) == 1, out
    assert (project.root / ".lock").read_text() == str(winner[0])        # not emptied by those who lost


def test_state_changed_by_another_process_is_not_overwritten(project):
    late = Project.open(project.root)
    project.lock()
    project.log_event("decision made elsewhere")
    project.unlock()
    late.lock()
    late.log_event("second")
    late.unlock()
    assert [h["event"] for h in Project.open(project.root).state["history"]] == ["decision made elsewhere", "second"]


def test_stale_lock_file_of_a_dead_process(project):
    (project.root / ".lock").write_text("999999")
    project.lock()
    assert (project.root / ".lock").read_text() == str(os.getpid())
    project.unlock()


@pytest.mark.skipif(os.geteuid() == 0, reason="root ignores permissions")
def test_read_only_project_opens_and_refuses_work_clearly(project):
    folders = [project.root, *[d for d in project.root.rglob("*") if d.is_dir()]]
    for d in folders:
        d.chmod(0o555)
    try:
        p = Project.open(project.root)
        with pytest.raises(PipelineError, match="read-only"):
            p.lock()
    finally:
        for d in folders:
            d.chmod(0o755)


@pytest.mark.parametrize("damage", ["", "{", "[]", '{"stage": "x"}', '{"outputs": 3}'])
def test_partial_checkpoint_is_never_trusted(project, damage):
    cp = Checkpoints(project)
    out = project.path("counts", "a.tsv")
    out.write_text("x")
    cp.write("alignment_completed", [out])
    assert cp.verify_files("alignment_completed", deep=True) == []
    cp.file("alignment_completed").write_text(damage)
    assert cp.verify_files("alignment_completed", deep=True)


def test_broken_link_counts_as_missing(project, tmp_path):
    source = tmp_path / "reads.fastq.gz"
    source.write_bytes(b"reads")
    link = project.path("data", "fastq", "a.fastq.gz")
    link.symlink_to(source)
    cp = Checkpoints(project)
    cp.write("data_acquired", [link])
    source.rename(tmp_path / "elsewhere")
    assert cp.verify_files("data_acquired") == ["missing output: data/fastq/a.fastq.gz"]


def test_cleanup_is_only_offered_while_the_kept_result_is_intact(project):
    cp = Checkpoints(project)
    bam, trimmed = project.path("alignment", "bam", "a.bam"), project.path("data", "trimmed", "a.fastq.gz")
    bam.write_bytes(b"B" * 3_000_000)
    trimmed.write_bytes(b"T")
    project.add_sample("a", trimmed={"r1": "data/trimmed/a.fastq.gz"})
    cp.write("alignment_completed", [bam])
    assert [f for f, _ in storage.cleanup_candidates(project, cp)] == [trimmed]
    st = bam.stat()
    with open(bam, "r+b") as f:             # damaged in the middle, with the same size and modification time
        f.seek(1_500_000)
        f.write(b"XXXX")
    os.utime(bam, ns=(st.st_atime_ns, st.st_mtime_ns))
    assert storage.cleanup_candidates(project, cp) == []


def _in_small_disk(tmp_path, code):
    """Run code with a real 1 MB file system mounted at argv[1] (a private mount; no administrator rights needed)."""
    probe = subprocess.run(["unshare", "-rm", "true"], capture_output=True)
    if probe.returncode:
        pytest.skip("private mounts are not available here")
    disk = tmp_path / "disk"
    disk.mkdir()
    script = tmp_path / "s.py"
    script.write_text(textwrap.dedent(code))
    return subprocess.run(["unshare", "-rm", "sh", "-c", 'mount -t tmpfs -o size=1m tmpfs "$1" && exec "$2" "$3" "$1"',
                           "sh", str(disk), sys.executable, str(script)], text=True, capture_output=True, timeout=60,
                          env=dict(os.environ, PYTHONPATH=SRC), cwd="/")


def test_full_disk_keeps_the_previous_project_state(tmp_path):
    r = _in_small_disk(tmp_path, """
        import json, sys
        from pathlib import Path
        from rnaseq_pipeline.project import Project
        p = Project.create("full", sys.argv[1])
        p.log_event("before")
        try:
            with open(Path(sys.argv[1]) / "filler", "wb", buffering=0) as f:
                while True: f.write(b"0" * 65536)
        except OSError: pass
        try:
            with open(Path(sys.argv[1]) / "filler2", "wb", buffering=0) as f:
                while True: f.write(b"0" * 512)
        except OSError: pass
        p.state["history"] += [{"event": "x" * 1000}] * 200
        try: p.save(); print("saved")
        except OSError as e: print("refused", e.errno)
        print(json.loads(p.state_file.read_text())["history"][-1]["event"])
        print([f.name for f in p.root.iterdir() if f.name.endswith(".tmp")])
    """)
    assert r.stdout.splitlines() == ["refused 28", "before", "[]"], r.stdout + r.stderr


def test_full_disk_during_a_step_is_explained_and_not_accepted(tmp_path):
    r = _in_small_disk(tmp_path, """
        import sys
        from types import SimpleNamespace as NS
        from rnaseq_pipeline import PipelineError, config, workflow
        from rnaseq_pipeline.checkpoint import Checkpoints
        from rnaseq_pipeline.project import Project
        p = Project.create("full", sys.argv[1])
        class S(workflow.Stage):
            key, title, depends = "count_matrix_completed", "COUNTS", ()
            def execute(self, ctx):
                f = p.path("counts", "m.tsv")
                with open(f, "wb") as fh: fh.write(b"0" * 3_000_000)
                return [f], {}, {}
        ctx = workflow.Context(p, config.load(), None, {"cpu_cores": 2, "ram_total_gb": 4})
        try: workflow.run_stage(ctx, 1, S())
        except PipelineError as e: print("explained:", e, "|", e.remedy)
        print("recorded:", Checkpoints(p).exists("count_matrix_completed"))
    """)
    assert "explained:" in r.stdout and "disk is full" in r.stdout and "free space" in r.stdout, r.stdout + r.stderr
    assert "recorded: False" in r.stdout


def test_status_json_is_complete_or_absent(project):
    s = headless.Session(project.root)
    s.finish("completed", 0)
    s.close()
    assert json.loads(s.status_path.read_text())["state"] == "completed"
    assert [f.name for f in s.dir.iterdir() if f.name.endswith(".tmp")] == []
