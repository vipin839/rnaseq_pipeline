"""HISAT2 alignment streamed into samtools sort (no SAM on disk), then indexed and validated."""
import os
import re
from pathlib import Path

from . import PipelineError, dependency_manager, runner, ui
from .evidence import digest
from .reference_manager import index_files


def show_aligners():
    """Every aligner with its real status, so it is always clear which one runs and why."""
    from . import config as C
    ui.section("ALIGNER")
    rows = [(name, status.split(" — ")[0], "installed" if runner.which(exe) else "not installed",
             status.split(" — ")[1] if " — " in status else "")
            for (name, status), exe in zip(C.ALIGNERS.values(), ("hisat2", "STAR"))]
    ui.table(rows, ["Aligner", "Status", "On this system", "Note"])
    ui.info("HISAT2 will be used (the only supported and validated aligner in this version)")


def sort_memory(cfg, threads, mem_gb):
    v = cfg.get("samtools_sort_memory_per_thread", "auto")
    if v not in (None, "auto"):
        if not re.match(r"^\d+[KMG]$", str(v)):
            raise PipelineError("samtools_sort_memory_per_thread must look like 768M or 2G")
        return str(v)
    # leave half the memory budget for HISAT2 (~8 GB for mammals); split the rest among sort threads
    per = int(max(256, min(2048, (mem_gb * 1024 * 0.4) / max(1, threads))))
    return f"{per}M"


def hisat2_command(project, sid, ref, cfg, threads, summary_file):
    r1, r2 = project.fastqs(sid)
    hp = cfg.get("hisat2_parameters", {})
    cmd = ["hisat2", "-p", str(threads), "-x", ref["index_prefix"], "--new-summary",
           "--summary-file", summary_file, "--rg-id", sid, "--rg", f"SM:{sid}"]
    if hp.get("dta", True):
        cmd.append("--dta")
    ss = ref.get("splice_sites")
    if (hp.get("use_known_splice_sites", True) and not ref.get("index_has_splice_sites") and ss
            and Path(ss).exists() and Path(ss).stat().st_size > 0):
        cmd += ["--known-splicesite-infile", ss]
    elif ref.get("no_splice_sites"):
        cmd.append("--no-spliced-alignment")  # genome without introns (e.g. bacteria)
    if r2:
        cmd += ["-1", r1, "-2", r2]
        if hp.get("no_mixed"):
            cmd.append("--no-mixed")
        if hp.get("no_discordant"):
            cmd.append("--no-discordant")
    else:
        cmd += ["-U", r1]
    cmd += [str(x) for x in hp.get("extra_args", [])]
    return cmd


def request(project, sid, ref, cfg, reads):
    """What this sample's alignment is made from: read, index and splice-site contents, options and tool versions.
    File locations and thread counts are left out (they do not change the alignments)."""
    r1, r2 = project.fastqs(sid)
    role = {str(r1): "<R1>", str(r2): "<R2>", str(ref["index_prefix"]): "<INDEX>",
            str(ref.get("splice_sites")): "<SPLICE_SITES>"}
    cmd = [role.get(str(c), str(c)) for c in hisat2_command(project, sid, ref, cfg, 0, "<SUMMARY>")]
    del cmd[cmd.index("-p"):cmd.index("-p") + 2]
    ss = ref.get("splice_sites") if "<SPLICE_SITES>" in cmd else None
    return {"schema": 1, "layout": "paired" if r2 else "single", "input_reads": reads,
            "reads": [digest(f) for f in (r1, r2) if f],
            "index": {f.name.split(".", 1)[1]: digest(f) for f in index_files(ref["index_prefix"]) or []},
            "splice_sites": digest(ss) if ss else None, "command": cmd,
            "tools": {t: dependency_manager.version_of(t) for t in ("hisat2", "samtools")}}


def outputs(project, sid):
    bam = project.path("alignment", "bam", f"{sid}.sorted.bam")
    return [bam, Path(str(bam) + ".bai"), project.path("alignment", "reports", f"{sid}.hisat2.summary")]


def parse_hisat2_summary(path):
    text = Path(path).read_text()
    out = {}
    m = re.search(r"Total (pairs|reads):\s+(\d+)", text)
    if m:
        out["unit"] = m.group(1)
        out["total"] = int(m.group(2))
    m = re.search(r"Overall alignment rate:\s+([\d.]+)%", text)
    if m:
        out["overall_alignment_rate"] = float(m.group(1))
    m = re.search(r"Aligned concordantly 1 time:\s+\d+\s+\(([\d.]+)%\)", text) or \
        re.search(r"Aligned 1 time:\s+\d+\s+\(([\d.]+)%\)", text)
    if m:
        out["uniquely_aligned_pct"] = float(m.group(1))
    m = re.search(r"Aligned concordantly >1 times:\s+\d+\s+\(([\d.]+)%\)", text) or \
        re.search(r"Aligned >1 times:\s+\d+\s+\(([\d.]+)%\)", text)
    if m:
        out["multi_aligned_pct"] = float(m.group(1))
    return out


def align_sample(project, sid, ref, cfg, threads, mem_gb, log_file):
    """Align one sample. BAM, index and summary are completed under partial names and then moved into place
    together, so a run that is killed at any point never leaves a mixture of old and new files that looks whole."""
    final, final_bai, final_summary = outputs(project, sid)
    tmp_dir = project.path("temp", f"sort_{sid}")
    tmp_dir.mkdir(parents=True, exist_ok=True)
    partial = final.with_name(f"{sid}.partial.bam")
    partial_bai = Path(str(partial) + ".bai")
    summary = project.path("temp", f"{sid}.hisat2.summary.partial")
    for stale in (partial, partial_bai, summary):
        stale.unlink(missing_ok=True)  # our own incomplete output from an interrupted run
    for t in tmp_dir.glob("*"):
        t.unlink()
    h = hisat2_command(project, sid, ref, cfg, threads, summary)
    s = ["samtools", "sort", "-@", str(max(1, threads - 1)), "-m", sort_memory(cfg, threads, mem_gb),
         "-T", tmp_dir / "chunk", "-o", partial, "-"]
    runner.run_pipeline([h, s], stage="alignment", sample=sid, log_file=log_file,
                        description=f"{sid}: HISAT2 | samtools sort")
    if runner.DRY_RUN:
        return final
    runner.run(["samtools", "quickcheck", "-v", partial], stage="alignment", sample=sid, log_file=log_file)
    runner.run(["samtools", "index", "-@", str(threads), partial], stage="alignment", sample=sid,
               log_file=log_file, description=f"{sid}: indexing BAM")
    for old in (final_bai, final_summary, final):
        old.unlink(missing_ok=True)
    os.replace(summary, final_summary)
    os.replace(partial_bai, final_bai)
    os.replace(partial, final)
    try:
        tmp_dir.rmdir()
    except OSError:
        pass
    return final
