"""`rnaseq-pipeline --validate-project DIR`: non-interactive project health report (PASS / WARNING / FAIL)."""
import fcntl
import os

from . import environment_manager, report_manager, system_check, ui, workflow
from .checkpoint import LEGACY
from .project import Project
from .secrets import exposed

PASS, WARN, FAIL = "PASS", "WARNING", "FAIL"
_LOG_LIMIT = 200_000_000      # larger logs are searched up to here


# Which health area each stage belongs to (section 47 of the stabilization plan).
AREA_OF = {"data_acquired": "DATA", "fastq_verified": "DATA", "raw_qc_completed": "QC", "quality_assessed": "QC",
           "trimming_completed": "QC", "reference_ready": "REFERENCE", "alignment_completed": "ALIGNMENT",
           "bam_qc_completed": "ALIGNMENT", "strandedness_determined": "ALIGNMENT",
           "stringtie_completed": "QUANTIFICATION", "featurecounts_completed": "QUANTIFICATION",
           "count_matrix_completed": "QUANTIFICATION", "design_confirmed": "DESIGN",
           "deseq2_completed": "DESEQ2 + RESULTS", "report_generated": "REPORT"}
AREAS = ["SYSTEM", "INSTALLATION", "CONFIGURATION", "DATA", "REFERENCE", "QC", "ALIGNMENT", "QUANTIFICATION",
         "DESIGN", "DESEQ2 + RESULTS", "REPORT", "SECURITY", "RESUME", "SCIENTIFIC VALIDATION"]
SCIENTIFIC = ["DATA", "REFERENCE", "QC", "ALIGNMENT", "QUANTIFICATION", "DESIGN", "DESEQ2 + RESULTS", "REPORT"]
_RANK = {PASS: 0, WARN: 1, FAIL: 2}


def _worst(states):
    return max(states, key=_RANK.get) if states else PASS


def _stage(ctx, st, results, deep):
    """(status, detail) of one step, judged by its own files. A file that cannot be reached, or a record made by an
    older version, leaves the result unconfirmed (WARNING); content that differs makes it wrong (FAIL)."""
    data = ctx.cp.read(st.key)
    if data is None:
        if ctx.cp.exists(st.key):
            return FAIL, "the record of this step is damaged"
        return WARN, "not run yet"
    outside = {o["path"] for o in data["outputs"] if os.path.isabs(o["path"])}
    own = {o["path"] for o in data["outputs"]} - outside
    # inputs are links inside the project: a dangling link means that the file outside was moved or removed
    outside |= {o for o in own if ctx.project.abs(o).is_symlink() and not ctx.project.abs(o).exists()}
    away = {f"missing output: {o}" for o in outside}
    unreachable, legacy, wrong = [], [], []
    for x in workflow.own_problems(ctx, st, data, deep):
        (unreachable if x in away else
         legacy if x.startswith(LEGACY) or x == workflow.UNTRACKED else wrong).append(x)
    if unreachable and wrong == ["HISAT2 index files missing"]:
        wrong = []
    if wrong:
        return FAIL, "; ".join(wrong[:3])
    failed = [d for d in st.depends if results.get(d, (PASS,))[0] == FAIL]
    if failed:
        return FAIL, f"made from an earlier step that failed this check ({workflow.BY_KEY[failed[0]].title})"
    if unreachable:
        first = unreachable[0].split(": ", 1)[1]
        return WARN, (f"{len(unreachable)} file(s) outside the project cannot be found, e.g. {first}; if they were "
                      "moved, use --relink OLD NEW")
    if legacy:
        return WARN, "made by an older version that kept no full checksums; unchanged as far as it can be checked"
    return PASS, "outputs re-verified"


def _can_continue(p):
    """Reasons why work on this project cannot go on from here (nothing is written to find out)."""
    why = []
    if not os.access(p.root, os.W_OK) or not os.access(p.state_file, os.W_OK):
        why.append("the project folder is read-only for your user")
    try:
        with open(p.path(".lock"), encoding="utf-8") as fh:
            try:
                fcntl.flock(fh, fcntl.LOCK_SH | fcntl.LOCK_NB)
            except BlockingIOError:
                why.append("it is open in another pipeline process")
    except OSError:
        pass
    return why


def _exposing(files):
    out = []
    for f in files:
        try:
            with open(f, encoding="utf-8", errors="replace") as fh:
                read = 0
                for line in fh:
                    read += len(line)
                    if exposed(line):
                        out.append(f)
                        break
                    if read > _LOG_LIMIT:
                        break
        except OSError:
            continue
    return out


def check(root, deep=True):
    """Return (overall, rows, first_pending); rows are (area, item, status, detail), grouped by AREAS.

    Read-only: works on an archive or read-only storage and never repairs anything. Whether the existing results are
    valid and whether work can continue here are separate questions with separate answers."""
    from . import config as C
    from . import dependency_manager
    rows = []
    p = Project.open(root)
    cfg = p.config()
    envs = environment_manager.Environments(cfg)
    envs.activate()
    ctx = workflow.Context(p, cfg, envs, system_check.collect(p.root))
    si = ctx.sysinfo
    warn_gb = (cfg.get("storage") or {}).get("min_free_gb_warn", 50)
    rows.append(("SYSTEM", "free space for this project", WARN if si["disk_free_gb"] < warn_gb else PASS,
                 f"{si['disk_free_gb']} GB free on {si['filesystem']} ({si['mountpoint']})"))
    # Missing or unusable tools do not make existing results invalid; they only matter for continuing.
    tools = dependency_manager.detect_tools()
    bad_tools = [f"{t['key']} ({t['status'].lower()})" for t in tools
                 if t["required"] and t["status"] not in ("AVAILABLE", "OPTIONAL")]
    rows.append(("INSTALLATION", "scientific tools", WARN if bad_tools else PASS,
                 f"needed to continue this project: {', '.join(bad_tools)}" if bad_tools else "all usable"))
    r_info, r_pkgs = dependency_manager.detect_r(envs.rscript())
    bad_r = ([] if r_info["status"] == "AVAILABLE" else ["R"]) + \
        [x["package"] for x in r_pkgs if x["required"] and x["status"] != "AVAILABLE"]
    rows.append(("INSTALLATION", "R + DESeq2 packages", WARN if bad_r else PASS,
                 f"missing: {', '.join(bad_r)}" if bad_r else f"R {r_info.get('version')}"))
    errs = C.validate(cfg, ctx.sysinfo["cpu_cores"])
    rows.append(("CONFIGURATION", "project_config.yaml", FAIL if errs else PASS, "; ".join(errs) or "valid"))
    results, first_pending = {}, None
    for i, st in enumerate(workflow.STAGES, 1):
        results[st.key] = status, why = _stage(ctx, st, results, deep)
        if why == "not run yet":
            first_pending = first_pending or st.title
        rows.append((AREA_OF[st.key], f"STEP {i}: {st.title}", status, why))
    bad = {s: r for s, r in p.samples.items() if r.get("status") in ("FAILED", "EXCLUDED")}
    rows.append(("DATA", f"{len(p.samples)} samples registered", WARN if bad else PASS,
                 f"{len(bad)} failed/excluded: {', '.join(list(bad)[:5])}" if bad else "all usable"))
    rep = p.path("reports", "final_pipeline_report.html")
    if rep.exists():
        try:
            probs = report_manager.validate(ctx)
        except Exception as e:          # damaged or missing source files are a finding, not a crash
            probs = [f"numbers cannot be compared with their files ({type(e).__name__}: {e})"]
        rows.append(("REPORT", rep.name, FAIL if probs else PASS, "; ".join(probs[:3]) or
                     "links resolve; key numbers (samples, input reads, alignment rate, mapped reads/%, assigned and counted reads, DE counts, thresholds, versions) match their source files"))
    if p.path("pipeline_manifest", "manifest.json").exists():
        from . import manifest
        probs = manifest.problems(p)
        rows.append(("REPORT", "reproducibility manifest", FAIL if probs else PASS, "; ".join(probs) or "complete"))
    records = [f for d in ("config", "reference", "pipeline_manifest", "headless", "checkpoints")
               for f in sorted(p.path(d).rglob("*")) if f.suffix in (".yaml", ".yml", ".json", ".jsonl") and f.is_file()]
    leaked = [p.rel(f) for f in _exposing([p.state_file, *records])]
    rows.append(("SECURITY", "stored credentials", FAIL if leaked else PASS,
                 f"found in {', '.join(leaked[:3])}; resuming removes them from the project settings; before sharing "
                 "the project, delete or edit the other files" if leaked else "none found in project files"))
    logs = [f for d in ("logs", "qc", "alignment") for f in sorted(p.path(d).rglob("*"))
            if f.suffix in (".log", ".jsonl", ".txt") and f.is_file()]
    old = [p.rel(f) for f in _exposing(logs)]
    rows.append(("SECURITY", "log files", WARN if old else PASS,
                 f"{len(old)} contain an access key or email address, e.g. {old[0]}; they are left as they are — remove "
                 "them before sharing the project" if old else "no access keys or email addresses"))
    memo, todo = {}, None
    for st in workflow.STAGES:
        status, _ = workflow.stage_status(ctx, st, deep=deep, memo=memo)
        if status != "VALID":
            todo = f"continue with: {st.title}" if status == "PENDING" else f"run again from: {st.title}"
            break
    rows.append(("RESUME", "what resuming would do", PASS, todo or "nothing to re-run; every step is valid"))
    why = _can_continue(p)
    # an archive that nobody can write to is not unhealthy, so this is stated without lowering the result
    rows.append(("RESUME", "work can continue here", PASS, "no: " + "; ".join(why) if why else "yes"))
    sci = _worst([r[2] for r in rows if r[0] in SCIENTIFIC])
    rows.append(("SCIENTIFIC VALIDATION", "independent cross-checks of all steps", sci,
                 {PASS: "every step's outputs and cross-checks re-verified",
                  WARN: "nothing is wrong, but not everything could be confirmed (see the warnings above)",
                  FAIL: "at least one scientific step failed re-verification (see BLOCKING ISSUES)"}[sci]))
    rows.sort(key=lambda r: AREAS.index(r[0]))
    overall = _worst([r[2] for r in rows])
    return overall, rows, first_pending


def show(root, overall, rows, first_pending):
    ui.header(f"PROJECT HEALTH — {root}")
    area = None
    for a, item, status, detail in rows:
        if a != area:
            ui.section(a)
            area = a
        ui.status({"PASS": "OK", "WARNING": "WARNING", "FAIL": "FAILED"}[status], f"{item:<48} {detail[:110]}")
    ui.section("AREA SUMMARY")
    for a in AREAS:
        st = _worst([r[2] for r in rows if r[0] == a])
        print(f"  {a:<24} {st}")
    blocking = [f"{a} — {item}: {detail}" for a, item, st, detail in rows if st == FAIL and a != "SCIENTIFIC VALIDATION"]
    nonblocking = [f"{a} — {item}: {detail}" for a, item, st, detail in rows if st == WARN and a != "SCIENTIFIC VALIDATION"]
    print("\nBLOCKING ISSUES: " + ("none" if not blocking else ""))
    for x in blocking:
        print(f"  - {x[:200]}")
    print("NON-BLOCKING ISSUES: " + ("none" if not nonblocking else ""))
    for x in nonblocking:
        print(f"  - {x[:200]}")
    print()
    sci = [r[2] for r in rows if r[0] == "SCIENTIFIC VALIDATION"][0]
    here = [r for r in rows if r[0] == "RESUME" and r[1] == "work can continue here"][0]
    print("EXISTING RESULTS: " + {PASS: "valid", WARN: "no error found, not fully confirmed", FAIL: "NOT VALID"}[sci])
    print("WORK CAN CONTINUE HERE: " + here[3])
    ui.rule("=")
    print(f"PROJECT HEALTH: {overall}")
    if overall == FAIL:
        print("  Stages marked FAILED will be re-run when you resume the project (rnaseq-pipeline --project DIR).")
    elif first_pending:
        print(f"  The analysis is not finished; next step: {first_pending}.")
    ui.rule("=")
