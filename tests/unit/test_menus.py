"""The program as a person uses it: in a terminal (pseudo-terminal), with a keyboard, in windows of different width."""
import errno
import json
import os
import pty
import re
import select
import shutil
import signal
import struct
import subprocess
import sys
import tempfile
import termios
import time
import fcntl
from pathlib import Path
from types import SimpleNamespace

import pytest

from conftest import ROOT
from rnaseq_pipeline import PipelineError, dashboard, dependency_manager, runs, samplesheet, ui, workflow
from rnaseq_pipeline.evidence import write_json
from rnaseq_pipeline.project import Project

ANSI = re.compile(r"\x1b\[[0-9;]*m")


class Terminal:
    """The installed program in a pseudo-terminal."""

    def __init__(self, home, args=(), columns=80, env=None, module="rnaseq_pipeline"):
        self.fd, child = pty.openpty()
        fcntl.ioctl(child, termios.TIOCSWINSZ, struct.pack("HHHH", 40, columns, 0, 0))
        e = {"HOME": str(home), "PATH": "/usr/bin:/bin", "LANG": "C.UTF-8", "TERM": "xterm", "PYTHONNOUSERSITE": "1",
             "PYTHONPATH": str(ROOT / "src"), **(env or {})}
        self.p = subprocess.Popen([sys.executable, "-m", module, "--projects-dir", str(Path(home) / "projects"), *args],
                                  stdin=child, stdout=child, stderr=child, env=e, cwd="/", start_new_session=True,
                                  preexec_fn=lambda: fcntl.ioctl(0, termios.TIOCSCTTY, 0))
        os.close(child)
        self.text, self.seen = "", 0

    def _read(self, wait):
        if select.select([self.fd], [], [], wait)[0]:
            try:
                data = os.read(self.fd, 65536)
            except OSError as e:
                if e.errno == errno.EIO:
                    return False
                raise
            self.text += data.decode("utf-8", "replace").replace("\r\n", "\n")
            return bool(data)
        return None

    def until(self, what, timeout=12):
        """Wait for a text after the last answer; returns everything printed since then."""
        end = time.monotonic() + timeout
        while what not in ANSI.sub("", self.text[self.seen:]):
            if time.monotonic() > end or self._read(0.2) is False:
                raise AssertionError(f"{what!r} did not appear in:\n{self.text[self.seen:][-3000:]}")
        return ANSI.sub("", self.text[self.seen:])

    def type(self, text):
        self.seen = len(self.text)
        os.write(self.fd, text.encode())

    def answer(self, what, text):
        got = self.until(what)
        self.type(text + "\n")
        return got

    def interrupt(self):
        """One Ctrl+C. It must be enough at any moment, also in the instant between printing a question and waiting."""
        self.type("\x03")

    def end(self, timeout=30):
        end = time.monotonic() + timeout
        while time.monotonic() < end and self._read(0.2) is not False:
            pass
        os.close(self.fd)
        return self.p.wait(timeout=10)


@pytest.fixture
def terminal(tmp_path):
    open_ones = []

    def start(*args, **kw):
        t = Terminal(kw.pop("home", tmp_path), args, **kw)
        open_ones.append(t)
        return t
    yield start
    for t in open_ones:
        if t.p.poll() is None:
            t.p.kill()
            t.p.wait()


def make(tmp_path, name="wheat drought trial".replace(" ", "_"), n=3):
    p = Project.create(name, tmp_path / "projects")
    for i in range(n):
        f = p.path("data", "fastq", f"s{i}_R1.fastq")
        f.write_text("@r\nACGT\n+\nIIII\n")
        p.add_sample(f"s{i}", source="local", layout="SINGLE", bio_unit=f"s{i}", r1=p.rel(f), r2=None)
    p.state["read_type"] = "single"
    p.save()
    return p


# ------------------------------------------------------------------------------------------------- windows and streams

@pytest.mark.parametrize("columns", [60, 80, 120])
def test_home_and_project_fit_the_window(tmp_path, terminal, columns):
    make(tmp_path)
    t = terminal(columns=columns)
    t.answer("Show the installation?", "n")
    home = t.answer("Select: ", "2")
    assert "wheat_drought_trial" in home and "0 of 15" in home and "choose a reference" in home
    t.answer("Select: ", "1")
    page = t.answer("Select: ", "11")
    assert "wheat_drought_trial | 3 samples | Full data | Step 1 of 15" in page
    assert "A reference genome is still to be chosen" in page
    t.answer("Select: ", "10")
    t.answer("Select: ", "8")
    assert t.end() == 0
    text = ANSI.sub("", t.text)
    assert "Goodbye." in text and [x for x in range(1, 9) if f"\n  {x}. " not in text] == []
    # a path has no place to break; everything else stays inside the window
    wide = [x for x in text.split("\n") if len(x) > columns and not re.search(r"\S{45,}", x)]
    assert not wide, wide


def test_no_color(tmp_path, terminal):
    t = terminal(env={"NO_COLOR": "1"})
    t.answer("Show the installation?", "n")
    t.answer("Select: ", "99")
    t.answer("between 1 and 8", "8")
    assert t.end() == 0 and "\x1b" not in t.text


def test_colour_is_never_the_only_sign(tmp_path, terminal):
    t = terminal("--project", str(tmp_path / "nothing"))
    assert t.end() == 1
    assert "\x1b[" in t.text or "STATUS: FAILED" in t.text
    assert "STATUS: FAILED" in t.text


@pytest.mark.parametrize("env", [{"PYTHONIOENCODING": "ascii"}, {"PYTHONIOENCODING": "latin-1"}])
def test_terminal_without_utf8(tmp_path, terminal, env):
    make(tmp_path)
    t = terminal("--project", str(tmp_path / "projects" / "RNAseq_wheat_drought_trial"), env=env)
    t.answer("Select: ", "9")                                 # the dry run prints dashes, arrows and comparison signs
    t.answer("PROJECT:", "")
    t.answer("Select: ", "10")
    assert t.end() == 0 and "Traceback" not in t.text and "UnicodeEncodeError" not in t.text


def test_redirected_streams_keep_the_numbers_and_ask_nothing_new(tmp_path):
    make(tmp_path)
    r = subprocess.run([sys.executable, "-m", "rnaseq_pipeline", "--projects-dir", str(tmp_path / "projects")],
                       input="2\n1\n10\n8\n", text=True, capture_output=True, cwd="/", timeout=60,
                       env={"HOME": str(tmp_path), "PATH": "/usr/bin:/bin", "PYTHONPATH": str(ROOT / "src")})
    assert r.returncode == 0 and "Goodbye." in r.stdout and "\x1b" not in r.stdout, r.stdout[-2000:] + r.stderr
    assert "PROJECT: wheat_drought_trial" in r.stdout and "Show the installation?" not in r.stdout


# ------------------------------------------------------------------------------------------- interruption and end of input

def test_ctrl_c_goes_back_and_never_accepts(tmp_path, terminal):
    p = make(tmp_path)
    before = p.state_file.read_bytes()
    t = terminal("--project", str(p.root))
    t.answer("Select: ", "5")                                 # replace the reads
    t.until("Local FASTQ files")
    t.until("Select: ")
    t.interrupt()
    assert "interrupted" in t.until("PROJECT:")
    t.until("Select: ")
    t.interrupt()                                            # at the menu itself: leaves the program
    assert t.end() == 130
    assert json.loads(p.state_file.read_text())["samples"].keys() == json.loads(before)["samples"].keys()


def test_ctrl_d_at_a_question_accepts_nothing(tmp_path, terminal):
    p = make(tmp_path)
    t = terminal("--project", str(p.root))
    t.answer("Select: ", "4")
    t.until("Exclude samples from the analysis? [y/N]: ")
    t.type("\x04")
    assert t.end() == 0
    assert all(r["status"] == "OK" for r in Project.open(p.root).samples.values())


def test_terminate_at_a_menu(tmp_path, terminal):
    p = make(tmp_path)
    t = terminal("--project", str(p.root))
    t.until("Select: ")
    os.kill(t.p.pid, signal.SIGTERM)
    assert t.end() == 143
    q = Project.open(p.root)
    q.lock()
    q.unlock()


@pytest.mark.parametrize("sig, code", [(signal.SIGTERM, 143), (signal.SIGHUP, 143), (signal.SIGINT, 130)])
def test_no_signal_is_lost_before_the_program_waits(tmp_path, sig, code):
    """The signal arrives after the last Python instruction and before the program sleeps. Python runs its handlers only
    between its own instructions, so the C functions raise() and "wait" are called here without any instruction between."""
    script = tmp_path / "s.py"
    script.write_text(f"""
import builtins, ctypes, functools, select, sys
from rnaseq_pipeline import Terminated, install_signal_handlers, ui
install_signal_handlers()
c_raise, sent = getattr(ctypes.CDLL(None), "raise"), []
def signal_first(wait):
    def call(*a):
        steps = [] if sent else [functools.partial(c_raise, {int(sig)})]
        sent.append(1)
        return list(map(functools.partial.__call__, steps + [functools.partial(wait, *a)]))[-1]
    return call
builtins.input, select.select = signal_first(input), signal_first(select.select)
try: ui._input("Select: ")
except Terminated: sys.exit(143)
except KeyboardInterrupt: sys.exit(130)
""")
    fd, child = pty.openpty()
    p = subprocess.Popen([sys.executable, str(script)], stdin=child, stdout=child, stderr=child, start_new_session=True,
                         env={"PATH": "/usr/bin:/bin", "PYTHONPATH": str(ROOT / "src"), "LANG": "C.UTF-8"})
    os.close(child)
    try:
        assert p.wait(timeout=10) == code
    finally:
        p.kill()
        p.wait()
        os.close(fd)


def test_a_problem_leads_back_to_the_project_menu(tmp_path, terminal):
    p = make(tmp_path)
    t = terminal("--project", str(p.root))
    t.answer("Select: ", "14")
    t.answer("Select [1]: ", "1")
    t.answer("Name of the bundle", str(tmp_path / "missing" / "x.zip"))
    t.answer("Write this bundle?", "y")
    page = t.until("PROJECT:")
    assert "STATUS: FAILED" in page and "Log files" in page
    t.answer("Select: ", "10")
    assert t.end() == 1                                       # a script still learns that the last action failed


def test_groups_of_the_sheet_are_shown_and_still_need_confirmation(tmp_path, monkeypatch, capsys):
    from rnaseq_pipeline import UserAbort, design
    p = make(tmp_path)
    p.samples["s1"]["bio_unit"] = "u"
    p.state["sheet_groups"] = {"s0": {"condition": "dry"}, "u": {"condition": "wet"}, "s2": {"condition": "wet"}}

    def stop(*a, **k):
        raise UserAbort("test")
    monkeypatch.setattr(ui, "choose", stop)
    with pytest.raises(UserAbort):
        design.interactive(p, ["s0", "u", "s2"], {}, p.config())
    out = capsys.readouterr().out
    assert "your sample sheet" in out and re.search(r"^\s*u\s+wet", out, re.M) and not p.state.get("design")


# ---------------------------------------------------------------------------------------------------- first use, new project

def test_first_use_offers_the_installation_and_no_is_no(terminal, request):
    home_dir = Path(tempfile.mkdtemp(prefix="h"))             # the programs cannot be installed below a long path
    request.addfinalizer(lambda: shutil.rmtree(home_dir))
    t = terminal(home=home_dir)
    page = t.answer("Show the installation?", "")
    assert "NOT READY" in page and "without administrator rights" in page
    t.answer("programs now? [Y/n]: ", "n")
    home = t.answer("Select: ", "8")
    assert "No projects yet" in home and t.end() == 0
    assert not (home_dir / ".rnaseq_pipeline" / "runtime").exists()


def test_an_installation_made_by_setup_is_seen_on_the_start_screen(tmp_path, terminal):
    """Its programs are not on PATH; they must not be called missing and offered again."""
    runtime = tmp_path / ".rnaseq_pipeline" / "runtime"
    for env, programs in (("rnaseq-tools", [t[1] for t in dependency_manager.TOOLS]), ("rnaseq-r", ["Rscript"])):
        prefix = runtime / "build-1" / "envs" / env
        (prefix / "conda-meta").mkdir(parents=True)
        (prefix / "bin").mkdir()
        for x in programs:
            (prefix / "bin" / x).write_text("#!/bin/sh\n")
            (prefix / "bin" / x).chmod(0o755)
    (runtime / "active").write_text("build-1")
    t = terminal(home=tmp_path)
    page = t.answer("Select: ", "8")
    assert "ready (installed by this program)" in page and "NOT READY" not in page and t.end() == 0


def test_new_project_from_a_sheet(tmp_path, terminal):
    reads = tmp_path / "my reads"
    reads.mkdir()
    for x in ("a_L1", "a_L2", "b", "c"):
        (reads / f"{x}.fastq").write_text(f"@{x}\nACGT\n+\nIIII\n")
    sheet = reads / "samples.tsv"
    t = terminal(columns=100)
    t.answer("Show the installation?", "n")
    t.answer("Select: ", "1")
    t.answer("Continue creating the project anyway?", "y")
    t.answer("Project name", "trial")
    t.answer("Parent directory", "")
    t.answer("Select: ", "8")
    t.answer("Name of the new sheet", str(sheet))
    t.until("written:")
    sheet.write_text(sheet.read_text() + "a_L1\ta_L1.fastq\t\ta\na_L2\ta_L2.fastq\t\ta\nb\tb.fastq\t\t\nc\tmissing.fastq\t\t\n")
    t.answer("Select: ", "7")
    t.answer("Sample sheet", str(sheet))
    assert "line 12: r1: file not found" in t.answer("Try again?", "y")
    sheet.write_text(sheet.read_text().replace("missing.fastq", "c.fastq"))
    t.answer("Select: ", "7")
    t.answer("Sample sheet", str(sheet))
    t.answer("Select: ", "1")
    page = t.answer("read type correct?", "n")
    assert "a_L1, a_L2 are taken as one biological sample (a)" in page
    t.answer("Select [5]: ", "1")
    t.answer("Which", "3") if "Which" in t.text[t.seen:] else t.answer("Select: ", "3")
    t.answer("New name [b]: ", "A_l1")
    t.answer("is used already", "b2")
    t.answer("Select [5]: ", "")
    t.answer("read type correct?", "y")
    t.until("4 sample(s) registered")
    t.type("\x04")
    t.end()
    p = Project.open(tmp_path / "projects" / "RNAseq_trial")
    assert {s: r["bio_unit"] for s, r in p.samples.items()} == {"a_L1": "a", "a_L2": "a", "b2": "b2", "c": "c"}
    p.lock()                                                   # not left locked
    p.unlock()


# ------------------------------------------------------------------------------------------------------------ sample sheet

def sheet(tmp_path, body, name="s.tsv"):
    for x in "abcd":
        (tmp_path / f"{x}.fq.gz").write_bytes(b"x")
    f = tmp_path / name
    f.write_bytes(body if isinstance(body, bytes) else body.encode())
    return f


def test_sheet_with_groups(tmp_path):
    f = sheet(tmp_path, "\ufeffSample;R1;R2;Biological sample;Condition\r\nx1;a.fq.gz;;x;dry\r\nx2;b.fq.gz;;x;dry\r\ny;c.fq.gz;;;wet\r\n", "s.csv")
    samples, groups = samplesheet.read(f)
    assert [(s["id"], s["bio_unit"], s["r1"].name, s["r2"]) for s in samples] == [
        ("x1", "x", "a.fq.gz", None), ("x2", "x", "b.fq.gz", None), ("y", "y", "c.fq.gz", None)]
    assert groups == {"x": {"condition": "dry"}, "y": {"condition": "wet"}}


@pytest.mark.parametrize("body,expected", [
    ("sample\tr1\nx\ta.fq.gz\nX\tb.fq.gz\n", ["line 3: the sample name 'X' is used already in line 2"]),
    ("sample\tr1\nx\ta.fq.gz\ny\ta.fq.gz\n", ["line 3: r1: this file is used already in line 2"]),
    ("sample\tr1\tr2\nx\ta.fq.gz\tb.fq.gz\ny\tc.fq.gz\t\n", ["paired-end (line 2) and single-end (line 3)"]),
    ("sample\tr1\n# note\n\nx y\ta.fq.gz\nz\tno.fq.gz\nw\t\nv\tnotes.txt\n",
     ["line 4: sample 'x y'", "line 5: r1: file not found", "line 6: r1 is empty", "line 7: r1: not a FASTQ"]),
    ("name\tr1\nx\ta.fq.gz\n", ["line 1: the column 'sample' is missing"]),
    ("sample\tr1\tr1\nx\ta.fq.gz\t\n", ["the column 'r1' is there twice"]),
    ("sample\tr1\tbiological_sample\tcondition\nx1\ta.fq.gz\tx\tdry\nx2\tb.fq.gz\tx\twet\n",
     ["line 3: 'x' has other values in condition than in line 2"]),
    ("sample\tr1\n", ["no sample"]), ("", ["no lines"]), (b"PK\x03\x04\xff\xfe\x00", ["not a text file"])])
def test_sheet_problems_name_their_line(tmp_path, body, expected):
    with pytest.raises(PipelineError) as e:
        samplesheet.read(sheet(tmp_path, body))
    assert all(x in str(e.value) for x in expected), str(e.value)


def test_template_is_valid_and_never_overwrites(tmp_path):
    f = samplesheet.write_template(tmp_path / "samples.tsv")
    with pytest.raises(PipelineError, match="no sample"):
        samplesheet.read(f)
    with pytest.raises(PipelineError, match="exists already"):
        samplesheet.write_template(f)
    s = [{"id": "x", "r1": tmp_path / "a.fq.gz", "r2": None, "bio_unit": "u"}]
    sheet(tmp_path, "")
    assert samplesheet.read(samplesheet.write(tmp_path / "again.tsv", s))[0][0]["bio_unit"] == "u"


# --------------------------------------------------------------------------------------------------------------- dashboard

@pytest.fixture
def ctx(tmp_path, monkeypatch):
    p = make(tmp_path)
    p.state["reference"] = {"id": "x"}
    c = SimpleNamespace(project=p, cfg=p.config(), samples=p.active_samples(), cp=workflow.Checkpoints(p))
    c.status = {st.key: ("PENDING", None) for st in workflow.STAGES}
    monkeypatch.setattr(workflow, "stage_status", lambda x, st, deep=False, memo=None: memo.setdefault(st.key, c.status[st.key]))
    return c


def upto(c, key):
    for st in workflow.STAGES:
        if st.key == key:
            return
        c.status[st.key] = ("VALID", None)


def state_of(c, key):
    return next(r for r in dashboard.steps(c) if r["key"] == key)["state"]


def test_every_state_is_told_apart(ctx):
    p = ctx.project
    upto(ctx, "strandedness_determined")
    p.state["qc_decision"] = {"decision": "skip"}
    p.samples["s2"].update(status="FAILED", failed_stage="fastq_verified")
    assert [state_of(ctx, k) for k in ("data_acquired", "fastq_verified", "trimming_completed",
                                       "strandedness_determined", "report_generated")] == \
        ["verified", "warning", "skipped", "waiting", "pending"]
    ctx.status["strandedness_determined"] = ("INVALID", "settings changed")
    assert state_of(ctx, "strandedness_determined") == "stale"
    for n, (status, shown) in enumerate((("failed", "failed"), ("interrupted", "interrupted"), ("running", "interrupted"))):
        rid = runs.new_id()
        write_json(p.path("runs", rid, "run.json"), {
            "run_id": rid, "started_at": f"2030-01-01T00:00:0{n}", "status": status,
            "steps": [{"step": "strandedness_determined", "action": "run", "status": status, "detail": "why"}]})
        assert state_of(ctx, "strandedness_determined") == shown
    assert set(r["state"] for r in dashboard.steps(ctx)) <= set(dashboard.WORDS)


def test_summary_says_what_is_needed_and_what_it_changes(ctx, capsys):
    upto(ctx, "design_confirmed")
    ctx.project.state["design_draft"] = {"columns": ["condition"], "rows": {
        "s0": {"condition": "dry"}, "s1": {"condition": ""}, "s2": {"condition": ""}}}
    lines = dict(dashboard.summary(ctx, dashboard.steps(ctx)))
    assert "| 3 samples | Full data | Step " in lines["line"] and "need your decision" in lines["state"]
    assert lines["Evidence"] == "1 of 3 samples have a group so far" and "direction" in lines["Effect"]
    ctx.project.samples["s0"]["pilot_max_reads"] = 1000
    assert "PILOT" in dict(dashboard.summary(ctx, dashboard.steps(ctx)))["line"]


def test_steps_affected_by_a_setting_and_a_step(ctx, monkeypatch):
    ctx.cp = SimpleNamespace(exists=lambda k: True, read=lambda k: {"outputs": [{"path": "counts/x.tsv"}]})
    keys = [s.key for s in dashboard.affected(ctx, dashboard.of_setting("alpha"))]
    assert "deseq2_completed" in keys and "report_generated" in keys and "alignment_completed" not in keys
    assert "alignment_completed" in [s.key for s in dashboard.affected(ctx, dashboard.of_setting("fastp_parameters.length_required"))]
    assert dashboard.of_setting("threads") == []


def test_damaged_project_does_not_hide_the_others(tmp_path, capsys):
    make(tmp_path)
    d = tmp_path / "projects" / "RNAseq_bad"
    d.mkdir()
    (d / "project.json").write_text("{")
    rows = [dashboard._project_row(x) for x in Project.list_projects(tmp_path / "projects")]
    assert rows[0][3] == "cannot be read" and rows[1][0] == "wheat_drought_trial"


def test_a_project_in_use_is_shown_as_running(tmp_path):
    p = make(tmp_path)
    p.lock()
    code = ("import sys; from rnaseq_pipeline import dashboard; print(dashboard._project_row(sys.argv[1])[4])")
    r = subprocess.run([sys.executable, "-c", code, str(p.root)], capture_output=True, text=True, cwd="/",
                       env={"PATH": "/usr/bin:/bin", "PYTHONPATH": str(ROOT / "src"), "HOME": str(tmp_path)})
    p.unlock()
    assert r.stdout.strip() == "running now", r.stderr
    assert dashboard._project_row(p.root)[4] != "running now"


def test_compare_two_runs(tmp_path):
    p = make(tmp_path)
    recs = []
    for i, genes in enumerate((["g1", "g2"], ["g2", "g3", "g4"])):
        rid = runs.new_id()
        d = p.path("runs", rid, "files", "results", "deseq2", "T_vs_C")
        d.mkdir(parents=True)
        (d / "significant_results.tsv").write_text("gene_id\tpadj\n" + "".join(f"{g}\t0.01\n" for g in genes))
        recs.append({"run_id": rid, "settings": {"alpha": 0.05 + i / 100, "x": {"y": 1}}, "samples_in_order": ["a"],
                     "outputs": {"counts/m.tsv": str(i), "same": "1", "reports/r.html": str(i)}})
    diff, files, genes = dashboard.compare(p, *recs)
    assert diff == [("setting alpha", "0.05", "0.060000000000000005")] and files == ["counts/m.tsv"]
    assert genes == [("T_vs_C", 2, 3, 1, 2, 1)]


def test_long_values_are_wrapped_only_in_a_terminal(monkeypatch, capsys):
    text = "word " * 40 + "/a/very/long/path/that/must/stay/in/one/piece/so/that/it/can/be/copied/from/the/screen"
    ui.kv([("Problem", text)])
    assert len(capsys.readouterr().out.splitlines()) == 1
    monkeypatch.setattr(sys.stdout, "isatty", lambda: True, raising=False)
    monkeypatch.setattr(ui, "width", lambda: 60)
    ui.kv([("Problem", text)])
    lines = capsys.readouterr().out.splitlines()
    assert len(lines) > 3 and any(x.strip().startswith("/a/very/long") and x.endswith("screen") for x in lines)
