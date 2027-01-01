"""Used by acceptance.sh: reads -> report with an installed copy, then the same project again after a restart."""
import csv
import hashlib
import json
import os
import subprocess
import sys
import time
import zipfile
from pathlib import Path

cmd, work = Path(sys.argv[1]), Path(sys.argv[2]).resolve()
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests" / "data"))
import make_synthetic  # noqa: E402

# a new login: nothing of the environment of the caller, only the system programs
ENV = {"HOME": os.environ["HOME"], "PATH": "/usr/bin:/bin", "LANG": "C.UTF-8", "TERM": "dumb",
       **{k: v for k, v in os.environ.items() if k == "RNASEQ_PIPELINE_HOME"}}
SAMPLES = ["Ctrl1", "Ctrl2", "Ctrl3", "Treat1", "Treat2", "Treat3"]


def run(*args, ok=(0,)):
    r = subprocess.run([str(cmd), *map(str, args)], cwd="/", env=ENV, stdin=subprocess.DEVNULL, capture_output=True, text=True)
    if r.returncode not in ok:
        sys.exit(f"FAILED ({r.returncode}): {' '.join(map(str, args))}\n{r.stdout[-3000:]}\n{r.stderr[-1500:]}")
    return r


def installed_copy():
    """Which files the command really uses: never those of a source checkout; and they are those of the package."""
    first = Path(cmd).read_text(errors="replace").splitlines()
    line = first[1] if first[0] == "#!/bin/sh" else first[0]            # a long path is started through sh
    python = os.environ.get("ACCEPTANCE_PYTHON") or next(          # named if the command is a start script of your own
        w.strip("'\"") for w in line.replace("#!", " ").split() if w.strip("'\"").split("/")[-1].startswith("python"))
    out = subprocess.run([python, "-I", "-c", "import rnaseq_pipeline as r; print(r.__file__)"], cwd="/", env=ENV,
                         capture_output=True, text=True, check=True).stdout.strip()
    place = Path(out).parent
    if not {"site-packages", "dist-packages"} & set(place.parts):
        sys.exit(f"FAILED: the command uses {place}, which is not an installed copy")
    if len(sys.argv) > 3:
        with zipfile.ZipFile(sys.argv[3]) as z:
            names = [n for n in z.namelist() if n.startswith("rnaseq_pipeline/")]
            other = [n for n in names if (place.parent / n).read_bytes() != z.read(n)]
        if other or not names:
            sys.exit(f"FAILED: installed files differ from the package: {other[:5]}")
    return {"python": python, "module": str(place), "compared_with_package": len(names) if len(sys.argv) > 3 else 0}


def main():
    t = time.monotonic()
    copy = installed_copy()
    data, cfg = work / "reads and genome", work / "user.yaml"        # a folder name with spaces
    make_synthetic.make(data, pairs_per_sample=20000)
    cfg.write_text(f'reference_store: "{work / "references"}"\n')
    spec = {"contract_version": 1, "name": "Acceptance", "library_type": "bulk", "client": "acceptance",
            "samples": [{"id": s, "r1": str(data / "fastq" / f"{s}_R1.fastq.gz"), "r2": str(data / "fastq" / f"{s}_R2.fastq.gz")}
                        for s in SAMPLES],
            "reference": {"kind": "custom", "fasta": str(data / "genome.fa"), "gtf": str(data / "annotation.gtf"),
                          "organism": "Synthetic", "assembly": "SYNTH1", "annotation_release": "v1"}}
    (work / "spec.json").write_text(json.dumps(spec))
    version = run("--version").stdout.strip()
    start = run("--config", cfg, "--projects-dir", work / "projects").stdout        # the start screen; the input is closed there
    if not any(x.startswith("Programs:") and x.split()[1] == "ready" for x in start.splitlines()):
        sys.exit(f"FAILED: the start screen does not call the installed programs ready:\n{start[:1500]}")
    project = Path(json.loads(run("--config", cfg, "--projects-dir", work / "projects", "--create-project",
                                  work / "spec.json").stdout)["project_dir"])
    asked = []
    while True:
        r = run("--config", cfg, "--headless-run", project, ok=(0, 75))
        if r.returncode == 0:
            break
        req = json.loads((project / "headless" / "status.json").read_text())["decision_request"]
        asked.append(req["key"])
        if len(asked) > 8:
            sys.exit(f"FAILED: the same questions again: {asked}")
        value = {"quality_gate.trimming": 0, "design.confirm": {
            "columns": ["condition"], "formula": "~ condition", "reference": "Control",
            "rows": {s: {"condition": "Control" if s.startswith("Ctrl") else "Treatment"} for s in SAMPLES}}}.get(req["key"], True)
        f = project / "headless" / "decisions.json"
        d = json.loads(f.read_text()) if f.exists() else {"contract_version": 1, "answers": {}}
        d["answers"][req["key"]] = {"value": value, "fingerprint": req["fingerprint"], "answered_by": "acceptance",
                                    "answered_at": "2026-01-01T00:00:00+00:00"}
        f.write_text(json.dumps(d))
    truth = {r["gene_id"]: r["direction"] for r in csv.DictReader(open(data / "truth.tsv"), delimiter="\t")}
    table = project / "results" / "deseq2" / "condition_Treatment_vs_Control" / "full_results.tsv"
    calls = {r["gene_id"]: r["regulation"] for r in csv.DictReader(open(table), delimiter="\t")}
    wrong = [g for g, c in calls.items() if (truth[g] if truth[g] != "none" else "ns") != c]
    missing = [g for g, d in truth.items() if d != "none" and g not in calls]
    if len(wrong) + len(missing) > 2:
        sys.exit(f"FAILED: the known differences were not found: wrong {wrong}, missing {missing}")
    report = project / "reports" / "final_pipeline_report.html"
    before = {f: f.read_bytes() for f in (table, report, project / "counts" / "gene_count_matrix.tsv")}
    run("--config", cfg, "--headless-run", project)                      # opened again: nothing may be done twice
    if any(f.read_bytes() != b for f, b in before.items()):
        sys.exit("FAILED: opening the finished project again changed its results")
    health = run("--config", cfg, "--validate-project", project).stdout
    if "PROJECT HEALTH: PASS" not in health:
        sys.exit("FAILED: health check\n" + health[-2500:])
    run("--config", cfg, "--project", project, "--export", work / "results.zip", "--yes")
    run("--verify-export", work / "results.zip")
    print(json.dumps({"result": "PASS", "command": str(cmd), **copy, "version": version, "seconds": round(time.monotonic() - t),
                      "questions_answered": asked, "known_changes": sum(d != "none" for d in truth.values()),
                      "calls_that_differ_from_the_truth": wrong + missing,
                      "counts_sha256": hashlib.sha256(before[project / "counts" / "gene_count_matrix.tsv"]).hexdigest(),
                      "results_sha256": hashlib.sha256(before[table]).hexdigest(), "report": str(report)}, indent=1))


main()
