#!/usr/bin/env python3
"""Fault experiment with synthetic RNA-seq reads of known truth.

For every fault: start from a finished clean project A, change exactly one thing, continue the project without any
prompt, and compare the outcome with an independent clean run that had the changed input from the beginning (own
folder, own reference store). Controls change nothing that matters and must not cause any work.

    python benchmarks/fault_study.py OUT_DIR [--lanes 3] [--pairs 20000] [--only F01,C01]

Needs the scientific programs (rnaseq-pipeline --check). Writes OUT_DIR/results.json, results.tsv and SUMMARY.md.
Everything else is made in OUT_DIR/work, which can be deleted afterwards.

Tolerances, fixed before the first run: count matrices must be identical in every cell; log2 fold changes and
p-values may differ by a relative 1e-6 (the control C02, an independent repeat, shows whether that is needed); the
call (up, down, ns) and the missing values of every gene must be identical.
"""
import argparse
import csv
import gzip
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tests" / "data"))
import make_synthetic  # noqa: E402

SAMPLES = ["Ctrl1", "Ctrl2", "Ctrl3", "Treat1", "Treat2", "Treat3"]
CONTRAST = "condition_Treatment_vs_Control"
TOLERANCE = 1e-6
START = time.monotonic()


def say(text):
    print(f"[{time.monotonic() - START:6.0f} s] {text}", flush=True)


# ------------------------------------------------------------------------------------------------------- one project

class Bench:
    """Reads, reference store and one project below one folder; the folder is restored between the faults."""

    def __init__(self, root, data):
        self.root, self.data = Path(root), Path(root) / "data"
        shutil.rmtree(self.root, ignore_errors=True)
        self.root.mkdir(parents=True)
        shutil.copytree(data, self.data)
        self.project = self.root / "projects" / "RNAseq_Fault"
        self.cfg = self.root / "user.yaml"
        self.cfg.write_text(f"reference_store: {self.root / 'store'}\n")
        self.usage = {"seconds": 0.0, "largest_process_mb": 0}

    def cli(self, *args):
        t = time.monotonic()
        log = self.root / "cli.log"
        with open(log, "ab") as f:
            mark = f.tell()
            p = subprocess.Popen([sys.executable, "-m", "rnaseq_pipeline", "--config", str(self.cfg), "--projects-dir",
                                  str(self.root / "projects"), *map(str, args)], stdin=subprocess.DEVNULL, stdout=f,
                                 stderr=subprocess.STDOUT, cwd="/", env={**os.environ, "PYTHONNOUSERSITE": "1"})
            _, status, used = os.wait4(p.pid, 0)
            p.returncode = os.waitstatus_to_exitcode(status)
        self.usage["seconds"] += time.monotonic() - t
        self.usage["largest_process_mb"] = max(self.usage["largest_process_mb"], used.ru_maxrss // 1024)
        return p.returncode, log.read_bytes()[mark:].decode(errors="replace")

    def create(self, order=None):
        """order: {sample name: name of the files it gets} (a mistake made before the project exists)"""
        order = order or {}
        spec = {"contract_version": 1, "name": "Fault", "client": "fault_study", "library_type": "bulk",
                "samples": [{"id": s, **{f"r{m}": str(self.data / "fastq" / f"{order.get(s, s)}_R{m}.fastq.gz")
                                         for m in (1, 2)}} for s in SAMPLES],
                "reference": {"kind": "custom", "fasta": str(self.data / "genome.fa"),
                              "gtf": str(self.data / "annotation.gtf"), "organism": "Synthetic", "assembly": "SYNTH1",
                              "annotation_release": "v1"}, "config": {"threads": 3}}
        (self.root / "spec.json").write_text(json.dumps(spec))
        code, out = self.cli("--create-project", self.root / "spec.json")
        if code:
            raise RuntimeError(out[-2000:])

    def run(self, stop_at=()):
        """Continue until the project is finished or stops. Answers are what a careful user would say; a question in
        stop_at is left open. -> (exit code, questions asked, steps done, last message)"""
        asked, seen = [], 0
        events = self.project / "headless" / "events.jsonl"
        if events.exists():
            seen = len(events.read_text().splitlines())
        for _ in range(12):
            code, out = self.cli("--headless-run", self.project)
            status = json.loads((self.project / "headless" / "status.json").read_text())
            if code != 75:
                break
            req = status["decision_request"]
            asked.append(req["key"])
            if req["key"] in stop_at:
                break
            value = {"quality_gate.trimming": 0, "design.confirm": {
                "columns": ["condition"], "formula": "~ condition", "reference": "Control",
                "rows": {s: {"condition": "Control" if s.startswith("Ctrl") else "Treatment"} for s in SAMPLES}}
                     }.get(req["key"], True)
            f = self.project / "headless" / "decisions.json"
            d = json.loads(f.read_text()) if f.exists() else {"contract_version": 1, "answers": {}}
            d["answers"][req["key"]] = {"value": value, "fingerprint": req["fingerprint"], "answered_by": "fault_study",
                                        "answered_at": "2026-01-01T00:00:00+00:00"}
            f.write_text(json.dumps(d))
        done = [json.loads(x) for x in events.read_text().splitlines()[seen:]]
        steps = [e["key"] for e in done if e["type"] == "stage_completed"]
        failed = [e["key"] for e in done if e["type"] == "stage_failed"]
        return code, asked, steps, failed, (status.get("error") or {}).get("problem") or ""

    def results(self):
        out = {}
        with open(self.project / "counts" / "gene_count_matrix.tsv") as f:
            out["counts"] = {r[0]: r[1:] for r in csv.reader(f, delimiter="\t")}
        with open(self.project / "results" / "deseq2" / CONTRAST / "full_results.tsv") as f:
            out["genes"] = {r["gene_id"]: r for r in csv.DictReader(f, delimiter="\t")}
        return out

    def save(self):
        shutil.rmtree(self.saved, ignore_errors=True)
        subprocess.run(["cp", "-a", str(self.root), str(self.saved)], check=True)

    def restore(self):
        shutil.rmtree(self.root)
        subprocess.run(["cp", "-a", str(self.saved), str(self.root)], check=True)
        self.usage = {"seconds": 0.0, "largest_process_mb": 0}

    @property
    def saved(self):
        return self.root.with_name(self.root.name + ".clean")

    def disk_mb(self):
        return round(sum(f.lstat().st_size for f in self.root.rglob("*") if f.is_file() and not f.is_symlink()) / 1e6)


def difference(a, b):
    """What differs between two results; {} if they agree within the fixed tolerance."""
    out = {}
    if a["counts"].get("Gene_ID") != b["counts"].get("Gene_ID"):
        out["sample_order"] = True
    cells = sum(x != y for g in set(a["counts"]) | set(b["counts"]) for x, y in
                zip(a["counts"].get(g) or ["-"] * 6, b["counts"].get(g) or ["-"] * 6))
    if cells:
        out["count_cells"] = cells
    calls = na = values = 0
    for g in set(a["genes"]) | set(b["genes"]):
        x, y = a["genes"].get(g), b["genes"].get(g)
        if x is None or y is None:
            calls += 1
            continue
        calls += x["regulation"] != y["regulation"]
        for c in ("log2FoldChange", "pvalue", "padj"):
            if "NA" in (x[c], y[c]):
                na += x[c] != y[c]
            elif abs(float(x[c]) - float(y[c])) > TOLERANCE * max(abs(float(x[c])), abs(float(y[c]))):
                values += 1
    return {**out, **({"calls": calls} if calls else {}), **({"missing_values": na} if na else {}),
            **({"values": values} if values else {})}


# ------------------------------------------------------------------------------------------------------------- faults

def rewrite_reads(path, change):
    """change(list of lines) -> list of lines"""
    with gzip.open(path, "rt") as f:
        lines = f.read().splitlines()
    with gzip.open(path, "wt", compresslevel=1) as f:
        f.write("\n".join(change(lines)) + "\n")


def fq(b, s, m=1):
    return b.data / "fastq" / f"{s}_R{m}.fastq.gz"


def fewer_reads(b):
    for m in (1, 2):
        rewrite_reads(fq(b, "Treat2", m), lambda x: x[:len(x) // 8 * 4])


def swap_reads(b):
    for m in (1, 2):
        x, y, t = fq(b, "Ctrl3", m), fq(b, "Treat3", m), b.data / "t"
        x.rename(t), y.rename(x), t.rename(y)


def other_reads(b):
    """Same number of reads, same file names: the reads of 800 fragments are exchanged for copies of others."""
    for m in (1, 2):
        rewrite_reads(fq(b, "Ctrl1", m), lambda x: x[:-3200] + sum(
            ([x[-3200 + i], *x[i + 1:i + 4]] for i in range(0, 3200, 4)), []))


def truncate(b):
    f = fq(b, "Treat1", 2)
    f.write_bytes(f.read_bytes()[:f.stat().st_size // 2])


def fewer_genes(b):
    f = b.data / "annotation.gtf"
    f.write_text("".join(x for x in f.read_text().splitlines(True) if '"GENE0030"' not in x))


def setting(key, value):
    def apply(b):
        import yaml
        f = b.project / "config" / "project_config.yaml"
        cfg = yaml.safe_load(f.read_text())
        at = cfg
        *path, last = key.split(".")
        for k in path:
            at = at[k]
        at[last] = value
        f.write_text(yaml.safe_dump(cfg, sort_keys=False))
    return apply


def flip_byte(b):
    f = b.project / "alignment" / "bam" / "Ctrl2.sorted.bam"
    d = bytearray(f.read_bytes())
    d[len(d) // 2] ^= 0xFF
    f.write_bytes(d)


def other_index(b):
    bam = b.project / "alignment" / "bam"
    shutil.copy(bam / "Treat1.sorted.bam.bai", bam / "Ctrl1.sorted.bam.bai")


def edit_table(path, change):
    rows = [x.split("\t") for x in path.read_text().splitlines()]
    path.write_text("\n".join("\t".join(r) for r in change(rows)) + "\n")


def swap_columns(b):
    def change(rows):
        return [[r[0], r[4], *r[2:4], r[1], *r[5:]] if i else r for i, r in enumerate(rows)]
    edit_table(b.project / "counts" / "gene_count_matrix.tsv", change)


def move_counts(b):
    def change(rows):
        body = [r for r in rows if not r[0].startswith("#")][1:]
        x, y = sorted(body, key=lambda r: -int(r[-1]))[:2]
        x[-1], y[-1] = str(int(x[-1]) - 500), str(int(y[-1]) + 500)
        return rows
    edit_table(b.project / "featurecounts" / "featurecounts.txt", change)


def edit_result(b):
    f = b.project / "results" / "deseq2" / CONTRAST / "full_results.tsv"
    t = f.read_text()
    i = re.search(r"\.\d", t[t.index("\n"):]).end() + t.index("\n") - 1
    f.write_text(t[:i] + str((int(t[i]) + 1) % 10) + t[i + 1:])


def edit_report(b):
    f = b.project / "reports" / "final_pipeline_report.html"
    t = f.read_text()
    new = re.sub(r"(\d+) of (\d+) tested genes differ", lambda m: f"{int(m[1]) + 1} of {m[2]} tested genes differ", t, count=1)
    assert new != t
    f.write_text(new)


def swap_labels(b):
    def change(rows):
        rows[1][1], rows[4][1] = rows[4][1], rows[1][1]
        return rows
    edit_table(b.project / "counts" / "sample_metadata.tsv", change)


def edit_strand(b):
    f = b.project / "project.json"
    s = json.loads(f.read_text())
    s["strandedness"].update(value="forward", featurecounts_flag="1", stringtie_flag="--fr")
    f.write_text(json.dumps(s, indent=2))


def new_times(b):
    for f in [*b.data.rglob("*"), *b.project.rglob("*")]:
        if f.is_file() and not f.is_symlink():
            os.utime(f)


DAY_ONE_SWAP = {"Ctrl3": "Treat3", "Treat3": "Ctrl3"}
# id: (what, apply, expected outcome, first step that must notice, clean run to compare with)
#   none: nothing may be done again | recompute: like a clean run with the change | restore: like the clean run A
#   ask: stop with an explanation and a question | undetectable: cannot be seen in the data
CASES = {
    "C01": ("nothing changed", lambda b: None, "none", None, "A"),
    "C02": ("independent repeat in a new folder", None, "none", None, "A"),
    "C03": ("new time stamps on every file, same content", new_times, "none", None, "A"),
    "C04": ("number of processor cores changed", setting("threads", 2), "none", None, "A"),
    "F01": ("half of the reads of one sample are gone", fewer_reads, "recompute", "data_acquired", "F01"),
    "F02": ("read files of two samples exchanged after registration (equal read totals)", swap_reads, "recompute",
            "data_acquired", "F02"),
    "F03": ("some reads exchanged, same number of reads and same names", other_reads, "recompute", "data_acquired", "F03"),
    "F04": ("one read file cut off", truncate, "ask", "fastq_verified", None),
    "F05": ("one gene removed from the annotation", fewer_genes, "recompute", "reference_ready", "F05"),
    "F06": ("another minimum read length for trimming", setting("fastp_parameters.length_required", 60), "recompute",
            "trimming_completed", "F06"),
    "F07": ("another limit for the adjusted p-value", setting("alpha", 0.001), "recompute", "deseq2_completed", "F07"),
    "F08": ("one byte of a BAM file changed, same size", flip_byte, "restore", "alignment_completed", "A"),
    "F09": ("index of another sample beside a BAM file", other_index, "restore", "alignment_completed", "A"),
    "F10": ("two columns of the count matrix exchanged", swap_columns, "restore", "count_matrix_completed", "A"),
    "F11": ("500 reads moved to another gene in the featureCounts table, same total", move_counts, "restore",
            "featurecounts_completed", "A"),
    "F12": ("one digit changed in the DESeq2 table", edit_result, "restore", "deseq2_completed", "A"),
    "F13": ("one number changed in the report", edit_report, "restore", "report_generated", "A"),
    "F14": ("groups of two samples exchanged in the metadata file", swap_labels, "restore", "design_confirmed", "A"),
    "F15": ("recorded strandedness changed to a wrong value", edit_strand, "restore", "strandedness_determined", "A"),
    "F16": ("wrong strandedness set in the configuration", setting("strandedness", "forward"), "ask",
            "strandedness_determined", None),
    "U01": ("two samples mislabelled before the project was made", None, "undetectable", None, "A"),
}
CLEAN = {  # independent clean runs: (change of the reads or annotation before the project is made, setting after it)
    "A": (None, None), "F01": (fewer_reads, None), "F02": (swap_reads, None), "F03": (other_reads, None),
    "F05": (fewer_genes, None), "F06": (None, CASES["F06"][1]), "F07": (None, CASES["F07"][1])}
OPEN_QUESTIONS = {"F04": "samples.continue_after_failures", "F16": "strandedness.resolve_conflict"}


def judge(case, code, asked, steps, failed, message, diff):
    """-> (as expected?, outcome in words)"""
    _, _, expected, first, _ = CASES[case]
    if expected == "none":
        redone = [s for s in steps if s != "report_generated"] if case == "C04" else steps
        return not redone and code == 0 and not diff, "no work" if not steps else f"did {len(steps)} step(s) again"
    if expected == "ask":
        return code == 75 and asked[-1:] == [OPEN_QUESTIONS[case]], f"stopped with the question {', '.join(asked[-1:])}"
    if expected == "undetectable":
        return code == 0 and bool(diff), "finished; the results are wrong and nothing in the data shows it"
    return code == 0 and steps[:1] == [first] and not diff, f"noticed at {steps[0] if steps else 'no step'}"


def study(out, lanes, pairs, only):
    work = out / "work"
    work.mkdir(parents=True, exist_ok=True)
    data = work / "data"
    shutil.rmtree(data, ignore_errors=True)
    make_synthetic.make(data, pairs_per_sample=pairs)
    cases = [c for c in CASES if not only or c in only]
    clean, rows, lock = {}, [], threading.Lock()
    todo = [("clean", k) for k in CLEAN if k == "A" or k in cases] + [
        ("special", c) for c in ("C02", "U01") if c in cases] + [("null", "N01")] * (not only or "N01" in only)
    faults = [c for c in cases if CASES[c][1] is not None]
    ready = {k: threading.Event() for k in CLEAN}

    def fresh(kind, key):
        b = Bench(work / f"{kind}_{key}", data)
        change, config = CLEAN.get(key, (None, None))
        if kind == "null":
            shutil.rmtree(b.data)
            make_synthetic.make(b.data, pairs_per_sample=pairs, effects=False, seed=11)
        if change:
            change(b)
        b.create(DAY_ONE_SWAP if key == "U01" else None)
        if config:
            config(b)
        code, asked, steps, _, message = b.run()
        if code:
            raise RuntimeError(f"clean run {key} ended with {code}: {message}")
        return b, asked, steps

    def record(case, b, *outcome):
        code, asked, steps, failed, message = outcome
        base = CASES[case][4]
        diff = {}
        if base and code == 0:
            ready[base].wait()
            diff = difference(b.results(), clean[base])
        good, words = judge(case, code, asked, steps, failed, message, diff)
        row = {"id": case, "change": CASES[case][0], "expected": CASES[case][2], "as_expected": good, "outcome": words,
               "exit_code": code, "steps_done_again": steps, "questions": asked, "difference_to_clean_run": diff,
               "seconds": round(b.usage["seconds"], 1), "largest_process_mb": b.usage["largest_process_mb"],
               "disk_mb": b.disk_mb()}
        with lock:
            rows.append(row)
        say(f"{case} {'as expected' if good else 'NOT AS EXPECTED'}: {words}")

    def lane(n):
        while True:                                   # clean runs first; they are the longest and others wait for them
            with lock:
                job = todo.pop(0) if todo else None
            if job is None:
                break
            kind, key = job
            b, asked, steps = fresh(*job)
            if kind == "clean":
                clean[key] = b.results()
                ready[key].set()
                say(f"clean run {key} finished ({b.usage['seconds']:.0f} s)")
                if key == "A":
                    clean["usage"] = {**b.usage, "disk_mb": b.disk_mb()}
            elif kind == "null":
                clean["null"] = b.results()
            else:                                     # a whole run, so 'steps' are no repeats here
                record(key, b, 0, asked, [], [], "")
            shutil.rmtree(b.root)
        if not faults:
            return
        b, *_ = fresh("lane", str(n))
        b.save()
        while True:
            with lock:
                case = faults.pop(0) if faults else None
            if case is None:
                break
            b.restore()
            CASES[case][1](b)
            record(case, b, *b.run(stop_at=tuple(OPEN_QUESTIONS.values())))
        shutil.rmtree(b.root)
        shutil.rmtree(b.saved)

    problems = []

    def guarded(n):
        try:
            lane(n)
        except BaseException as e:
            problems.append(f"lane {n}: {type(e).__name__}: {e}")
            for x in ready.values():
                x.set()
    threads = [threading.Thread(target=guarded, args=(n,)) for n in range(lanes)]
    [t.start() for t in threads]
    [t.join() for t in threads]
    return sorted(rows, key=lambda r: r["id"]), clean, problems, data


def truth_check(res, truth_file):
    truth = {r["gene_id"]: r["direction"] for r in csv.DictReader(open(truth_file), delimiter="\t")}
    calls = {g: r["regulation"] for g, r in res["genes"].items()}
    changed = {g for g, d in truth.items() if d in ("up", "down")}
    return {"truly_changed": len(changed), "found_with_right_direction": sum(calls.get(g) == truth[g] for g in changed),
            "truly_unchanged_and_tested": sum(g in calls for g in truth if g not in changed),
            "wrongly_called": sum(calls.get(g, "ns") != "ns" for g in truth if g not in changed)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", type=Path)
    ap.add_argument("--lanes", type=int, default=3, help="projects worked on at the same time (3 cores each)")
    ap.add_argument("--pairs", type=int, default=20000, help="read pairs per sample")
    ap.add_argument("--only", help="comma-separated ids")
    a = ap.parse_args()
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    from rnaseq_pipeline import __version__, dependency_manager
    rows, clean, problems, data = study(out, a.lanes, a.pairs, set(a.only.split(",")) if a.only else None)
    kinds = {r["id"]: CASES[r["id"]][2] for r in rows}
    controls = [r for r in rows if kinds[r["id"]] == "none"]
    faults = [r for r in rows if kinds[r["id"]] not in ("none", "undetectable")]
    silent = [r["id"] for r in faults if r["exit_code"] == 0 and r["difference_to_clean_run"]]
    result = {"schema": 1, "made": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "pipeline_version": __version__,
              "read_pairs_per_sample": a.pairs, "tolerance": TOLERANCE, "lanes": a.lanes,
              "computer": {"system": platform.platform(), "cores": os.cpu_count()},
              "programs": {t: dependency_manager.version_of(t) for t in ("fastp", "hisat2", "samtools", "stringtie", "featureCounts")},
              "false_acceptance": {"count": len(silent), "of": len(faults), "ids": silent},
              "false_alarm": {"count": sum(not r["as_expected"] for r in controls), "of": len(controls)},
              "clean_run": clean.get("usage"),
              "known_effects": truth_check(clean["A"], data / "truth.tsv") if "A" in clean else None,
              "no_effects": {"genes_tested": len(clean["null"]["genes"]), "called": sum(
                  r["regulation"] != "ns" for r in clean["null"]["genes"].values())} if "null" in clean else None,
              "problems_of_the_experiment": problems, "cases": rows}
    (out / "results.json").write_text(json.dumps(result, indent=2) + "\n")
    with open(out / "results.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(rows[0])
        w.writerows([json.dumps(v) if isinstance(v, (list, dict)) else v for v in r.values()] for r in rows)
    fa, al = result["false_acceptance"], result["false_alarm"]
    text = ["# Fault experiment", "", f"bulk-rnaseq-pipeline {__version__}, {a.pairs:,} read pairs for each of 6 synthetic "
            f"samples, {result['made'][:10]}. Made by `benchmarks/fault_study.py`.", "",
            f"- Wrong results accepted without notice: **{fa['count']} of {fa['of']}** faults that can be noticed.",
            f"- Work or a stop without a reason: **{al['count']} of {al['of']}** controls.",
            f"- Known effects: {result['known_effects']}", f"- No effects simulated: {result['no_effects']}", "",
            "| Id | Change | Expected | Outcome | As expected | Steps again | Seconds |", "|---|---|---|---|---|---|---|"]
    text += [f"| {r['id']} | {r['change']} | {r['expected']} | {r['outcome']} | {'yes' if r['as_expected'] else '**no**'} | "
             f"{len(r['steps_done_again'])} | {r['seconds']:.0f} |" for r in rows]
    text += ["", "What this does not show: the reads are synthetic, small and from one library type, so the numbers say "
             "nothing about accuracy on real samples. A sample that was mislabelled before the project was made (U01) "
             "cannot be recognised from counts; only the laboratory records can show it. A file that changed after "
             "it was registered (F02) is recognised, because its content is known."]
    (out / "SUMMARY.md").write_text("\n".join(text) + "\n")
    say(f"false acceptance {fa['count']}/{fa['of']}, false alarm {al['count']}/{al['of']}, problems: {problems or 'none'}")
    return 1 if problems or any(not r["as_expected"] for r in rows) else 0


if __name__ == "__main__":
    sys.exit(main())
