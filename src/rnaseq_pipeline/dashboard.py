"""What the user sees first: the state of the installation and the projects (home), and of one project (dashboard).

Everything shown is read from the project when it is shown. The home page reads records only; the dashboard also
checks sizes, times and settings; the full contents are compared when the work continues or with 'Validate'."""
import fcntl
import json
import shutil
from pathlib import Path

from . import __version__, dependency_manager, runner, runs, setup_runtime, strandedness, ui, workflow
from .checkpoint import Checkpoints
from .project import Project

DECISIONS = {
    "quality_assessed": (
        "Trimming needs your decision", "the quality report of every sample, with a recommendation",
        "trim: adapter sequence and poor read ends are removed from all samples; skip: reads are used as they are"),
    "strandedness_determined": (
        "The strandedness of the library needs your decision",
        "a test of the aligned reads of every sample, with a suggestion",
        "it decides which reads count for a gene; a wrong choice loses about half of the reads or nearly all of them"),
    "design_confirmed": (
        "The groups of the samples need your decision", None,
        "it decides which samples are compared and in which direction; nothing is taken from file names"),
}
WORDS = ("verified", "skipped", "warning", "running", "waiting", "pending", "stale", "failed", "interrupted")


def in_use(root):
    """True if a pipeline process works on this project now."""
    try:
        with open(Path(root) / ".lock", encoding="utf-8") as f:
            fcntl.flock(f, fcntl.LOCK_SH | fcntl.LOCK_NB)
            fcntl.flock(f, fcntl.LOCK_UN)
    except BlockingIOError:
        return True
    except OSError:
        pass
    return False


def _last_run(p):
    """(step key, state, reason) of the step at which the last run ended early, or (None, None, None)."""
    rec = next(iter(runs.history(p)), {})
    step = next((s for s in reversed(rec.get("steps") or []) if s.get("action") == "run"), {})
    status = step.get("status")
    if status == "running":                       # the process ended without a word (nobody else holds the project)
        status = "interrupted"
    if status in ("failed", "interrupted"):
        return step.get("step"), status, step.get("detail")
    return None, None, None


def steps(ctx, deep=False):
    """[{number, key, title, state, detail}] for all steps, in order. Exactly one state of WORDS for each."""
    p, memo, out = ctx.project, {}, []
    ended, how, why_ended = _last_run(p)
    for i, st in enumerate(workflow.STAGES, 1):
        s, why = workflow.stage_status(ctx, st, deep, memo)
        ready = all(memo.get(d, workflow.stage_status(ctx, workflow.BY_KEY[d], deep, memo))[0] == "VALID"
                    for d in st.depends)
        lost = [x for x, r in p.samples.items() if r.get("status") == "FAILED" and r.get("failed_stage") == st.key]
        if s == "VALID":
            state, detail = "verified", ""
            if st.key == "trimming_completed" and (p.state.get("qc_decision") or {}).get("decision") == "skip":
                state, detail = "skipped", "not needed: reads are used as they are"
            elif lost:
                state, detail = "warning", f"left out after a problem: {', '.join(lost[:5])}"
        elif st.key == ended:
            state, detail = how, why_ended or why or ""
        elif s == "INVALID":
            state, detail = "stale", why or ""
        elif st.key in DECISIONS and ready and not (
                st.key == "quality_assessed" and ctx.cfg.get("trim_adapters", "ask") != "ask"):
            state, detail = "waiting", DECISIONS[st.key][0]
        else:
            state, detail = "pending", ""
        out.append({"number": i, "key": st.key, "title": st.title, "state": state, "detail": detail})
    return out


def affected(ctx, keys):
    """Steps with a result that depend on the given steps (these included), in order."""
    hit = set(keys)
    for st in workflow.STAGES:
        if hit & set(st.depends):
            hit.add(st.key)
    return [st for st in workflow.STAGES if st.key in hit and ctx.cp.exists(st.key)]


def of_setting(name):
    """Steps whose result depends on a setting."""
    return [st.key for st in workflow.STAGES for r in st.result_settings
            if name == r or name.startswith(r + ".") or r.startswith(name + ".")]


def show_affected(ctx, keys, title="THIS CHANGES"):
    hit = affected(ctx, keys)
    if not hit:
        ui.info("no finished step depends on this")
        return hit
    ui.section(title)
    n = {st.key: i for i, st in enumerate(workflow.STAGES, 1)}
    for st in hit:
        files = (ctx.cp.read(st.key) or {}).get("outputs") or []
        folders = sorted({str(Path(f["path"]).parent) for f in files if not Path(f["path"]).is_absolute()})
        print(ui.fill(f"{n[st.key]:>2}. {st.title}" + (f": {', '.join(folders[:3])}" if folders else ""), "  ", "      "))
    print(ui.fill("These steps are checked again. A step is repeated only if what it uses has changed. Earlier results "
                  "that no longer fit are moved to the folder 'superseded', not deleted.", "  ", "  "))
    return hit


def _design_evidence(p):
    draft = p.state.get("design_draft") or {}
    units = p.state.get("count_units") or list((draft.get("rows") or {})) or p.active_samples()
    done = sum(1 for r in (draft.get("rows") or {}).values() if r.get("condition"))
    return f"{done} of {len(units)} samples have a group so far"


def summary(ctx, rows):
    """Lines (kind, text) that say where the project stands and what to do."""
    p = ctx.project
    n, total = len(p.active_samples()), len(p.samples)
    pilot = any(p.samples[s].get("pilot_max_reads") for s in p.active_samples())
    todo = next((r for r in rows if r["state"] not in ("verified", "skipped", "warning")), None)
    out = [("line", " | ".join([p.state.get("display_name") or p.name,
                                f"{n} sample{'' if n == 1 else 's'}" + (f" of {total}" if n != total else ""),
                                "no reads yet" if not total else "PILOT: part of the reads" if pilot else "Full data",
                                f"Step {todo['number']} of {len(rows)}" if todo else
                                f"All {len(rows)} steps verified"]))]
    if not n:
        return out + [("next", "choose 1 to add reads" if not total else "choose 4 to see why no sample can be used")]
    if not p.state.get("reference"):
        out.append(("state", "A reference genome is still to be chosen"))
        return out + [("next", "choose 1; you will be asked for it")]
    if todo is None:
        return out + [("next", "read the report (12), or write a bundle for sharing (14)")]
    state, title = todo["state"], todo["title"]
    if state == "waiting":
        what, evidence, effect = DECISIONS[todo["key"]]
        if todo["key"] == "design_confirmed":
            evidence = _design_evidence(p)
        elif todo["key"] == "strandedness_determined":
            hints = strandedness.metadata_hints(p)
            evidence += f"; the sample descriptions say: {'; '.join(hints[:2])}" if hints else ""
        return out + [("state", what), ("Evidence", evidence), ("Effect", effect),
                      ("next", "choose 1; you see the evidence before you decide")]
    if state == "failed":
        out += [("state", f"FAILED at: {title}"), ("Problem", todo["detail"]),
                ("Safe", "earlier steps are kept and are checked before they are used"),
                ("Log", str(p.path("logs", todo["key"])) if p.path("logs", todo["key"]).is_dir()
                 else str(p.path("logs", "pipeline_errors.log")))]
        return out + [("next", "correct the cause, then choose 1 to try this step again")]
    if state == "interrupted":
        out += [("state", f"INTERRUPTED at: {title}"), ("Safe", "unfinished files are not used; finished samples are kept")]
        return out + [("next", "choose 1 to continue")]
    if state == "stale":
        out += [("state", f"OUT OF DATE: {title}"), ("Reason", todo["detail"])]
        return out + [("next", "choose 9 to see what would run, or 1 to bring it up to date")]
    return out + [("state", f"Next: {title}"), ("next", "choose 1 to continue")]


def show(ctx):
    rows = steps(ctx)
    lines = summary(ctx, rows)
    print()
    print(ui.strong(ui.fill(lines[0][1])))
    pairs = []
    for kind, text in lines[1:]:
        if kind == "state":
            print(ui.fill(text))
        else:
            pairs.append(("Next" if kind == "next" else kind, text))
    lost = [s for s, r in ctx.project.samples.items() if r.get("status") == "FAILED"]
    if lost:
        pairs.insert(0, ("Warning", f"{len(lost)} sample(s) failed and are left out: {', '.join(lost[:5])}"))
    ui.kv(pairs, indent=2)
    return rows


def show_steps(ctx):
    ui.section("ALL STEPS")
    rows = steps(ctx)
    for r in rows:
        print(ui.fill(r["title"] + (f": {r['detail']}" if r["detail"] else ""), f"{r['number']:>3}. {r['state']:<11}  ",
                      " " * 18))
    print(ui.fill("verified: done and unchanged; stale: something it depends on has changed; waiting: needs your "
                  "decision; skipped: done, nothing was needed", "", ""))


# ------------------------------------------------------------------------------------------------------------ home

def missing_programs(envs):
    """Required programs that are not on this computer. Only looks; whether they work is tested by 'Setup'."""
    gone = [t[1] for t in dependency_manager.TOOLS if t[6] and not runner.which(t[1])]   # also those of --setup
    return gone + ([] if envs.rscript() else ["R"])


def _project_row(root):
    try:
        p = Project.open(root)
        cp, n = Checkpoints(p), len(workflow.STAGES)
        last = 0
        for i, st in enumerate(workflow.STAGES, 1):
            if cp.read(st.key) is None:
                break
            last = i
        ended, how, _ = _last_run(p)
        lost = sum(r.get("status") == "FAILED" for r in p.samples.values())
        if in_use(root):
            now = "running now"
        elif last == n:
            now = "read the report"
        elif not p.samples:
            now = "add reads"
        elif not p.state.get("reference"):
            now = "choose a reference"
        elif ended and cp.read(ended) is None:
            now = f"{how}: resume"
        elif workflow.STAGES[last].key in DECISIONS:
            now = "needs your decision"
        else:
            now = "resume"
        name = p.state.get("display_name") or p.name
        return (name, f"{len(p.active_samples())}", f"{last} of {n}", f"{lost} failed sample(s)" if lost else "-", now)
    except Exception as e:                       # one damaged project must not hide the others
        ui.log.debug("project %s cannot be shown", root, exc_info=True)
        return (Path(root).name, "?", "?", "cannot be read", "choose 3 to check it" if not isinstance(e, PermissionError)
                else "no permission")


def home(app, limit=5):
    gone = missing_programs(app.envs)
    try:
        managed = setup_runtime.active(app.cfg)
        health = "ready" if not gone else f"NOT READY: {len(gone)} program(s) missing ({', '.join(gone[:4])}" + \
            (", ..." if len(gone) > 4 else "") + "); choose 4"
        health += " (installed by this program)" if managed and not gone else ""
    except Exception as e:
        health = f"DAMAGED: {e}; choose 4"
    d = app.projects_dir
    there = d if d.is_dir() else next(x for x in d.resolve().parents if x.is_dir())
    try:
        free = f"{shutil.disk_usage(there).free / 1e9:.0f} GB free"
    except OSError:
        free = "free space unknown"
    ui.kv([("Version", __version__), ("Programs", health), ("Projects in", f"{d} ({free})")])
    try:
        found = Project.list_projects(d)
        found.sort(key=lambda x: (x / "project.json").stat().st_mtime, reverse=True)
    except OSError as e:
        ui.warn(f"the project folder cannot be read: {e}")
        found = []
    if found:
        print()
        ui.table([_project_row(x) for x in found[:limit]], ["Recent project", "Samples", "Verified steps", "Warnings", "Next"])
        if len(found) > limit:
            print(f"  ... and {len(found) - limit} more (choose 2)")
    else:
        print(ui.fill("No projects yet. Choose 1 to begin."))
    return gone


# --------------------------------------------------------------------------------------------------- compare two runs

def _significant(folder):
    out = {}
    for f in sorted((folder / "results" / "deseq2").glob("*/significant_results.tsv")):
        lines = f.read_text(encoding="utf-8").splitlines()
        out[f.parent.name] = {x.split("\t", 1)[0] for x in lines[1:] if x.strip()}
    return out


def _flat(d, prefix=""):
    out = {}
    for k, v in (d or {}).items():
        out.update(_flat(v, f"{prefix}{k}.") if isinstance(v, dict) else {f"{prefix}{k}": v})
    return out


def compare(p, old, new):
    """Differences between two complete runs, from their records and the kept copies of their results."""
    diff = []
    for title, a, b in (("setting", old.get("settings"), new.get("settings")),
                        ("decision", old.get("decisions"), new.get("decisions")),
                        ("reference", old.get("reference"), new.get("reference"))):
        a, b = _flat(a), _flat(b)
        diff += [(f"{title} {k}", json.dumps(a.get(k)), json.dumps(b.get(k))) for k in sorted(set(a) | set(b))
                 if a.get(k) != b.get(k)]
    if old.get("samples_in_order") != new.get("samples_in_order"):
        diff.append(("samples", ", ".join(old.get("samples_in_order") or []), ", ".join(new.get("samples_in_order") or [])))
    if old.get("pipeline_version") != new.get("pipeline_version"):
        diff.append(("pipeline version", old.get("pipeline_version"), new.get("pipeline_version")))
    a, b = old.get("outputs") or {}, new.get("outputs") or {}
    files = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k) and not k.startswith("reports/"))
    genes = []
    sa, sb = (_significant(p.path("runs", r["run_id"], "files")) for r in (old, new))
    for c in sorted(set(sa) | set(sb)):
        x, y = sa.get(c), sb.get(c)
        genes.append((c, "-" if x is None else len(x), "-" if y is None else len(y),
                      "-" if None in (x, y) else len(x & y), "-" if None in (x, y) else len(y - x),
                      "-" if None in (x, y) else len(x - y)))
    return diff, files, genes


def show_compare(p):
    done = [r for r in runs.history(p) if r.get("status") == "complete" and p.path("runs", r["run_id"], "files").is_dir()]
    if len(done) < 2:
        ui.info(f"{len(done)} complete run(s) recorded; two are needed for a comparison")
        return
    names = [f"{r['started_at'][:16].replace('T', ' ')} UTC  {r['run_id'][-8:]}" for r in done]
    new = done[ui.choose("NEWER RUN", names, default=0)]
    rest = [r for r in done if r is not new]
    old = rest[ui.choose("COMPARE WITH", [names[done.index(r)] for r in rest], default=0)]
    diff, files, genes = compare(p, old, new)
    ui.section("DIFFERENT INPUTS AND CHOICES")
    ui.table(diff or [("none", "", "")], ["What", "Earlier", "Later"], max_col=60)
    ui.section("SIGNIFICANT GENES")
    ui.table(genes, ["Comparison", "Earlier", "Later", "In both", "Only later", "Only earlier"], max_col=60)
    ui.info(f"{len(files)} result file(s) differ" + (f", for example {files[0]}" if files else ""))
