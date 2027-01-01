"""A small example with real public data: baker's yeast, wild type, little against much glucose (SRP314352, GEO/SRA/ENA;
2 + 2 biological replicates). It uses the first reads of each run only, so it is a test of the program and an
exercise, not an analysis to draw conclusions from.

    python benchmarks/public_example.py COMMAND OUT_FOLDER [--reads 300000]     COMMAND: the installed rnaseq-pipeline

Known biology it is compared with: without glucose repression, genes for other sugars, for high-affinity sugar uptake and
for growth on ethanol are switched on (HXT2, HXT6, HXT7, SUC2, ADH2, JEN1, CTA1, FBP1, PCK1).
Downloads about 100 MB of reads and the yeast reference (Ensembl 112). Nothing is sent but the requests for these files."""
import argparse
import csv
import gzip
import json
import subprocess
import time
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

RUNS = {"Low1": ("SRR14208248", "LowGlucose"), "Low2": ("SRR14208249", "LowGlucose"),
        "High1": ("SRR14208246", "HighGlucose"), "High2": ("SRR14208247", "HighGlucose")}
EXPECTED_UP = {"HXT2": "YMR011W", "HXT6": "YDR343C", "HXT7": "YDR342C", "SUC2": "YIL162W", "ADH2": "YMR303C", "JEN1": "YKL217W",
               "CTA1": "YDR256C", "FBP1": "YLR377C", "PCK1": "YKR097W"}


def first_reads(url, target, reads):
    """The first complete records of a gzip file on a server, without fetching the rest."""
    for attempt in range(5):
        try:
            unpack, text = zlib.decompressobj(31), b""
            with urllib.request.urlopen(url, timeout=60) as r:
                while text.count(b"\n") < 4 * reads:
                    block = r.read(1 << 20)
                    if not block:
                        break
                    text += unpack.decompress(block)
            lines = text.split(b"\n")[:4 * reads]
            if len(lines) < 4 * reads:
                raise OSError("the file ended early")
            with gzip.open(target, "wb", compresslevel=1) as f:
                f.write(b"\n".join(lines) + b"\n")
            return
        except (OSError, zlib.error) as e:
            print(f"  {target.name}: {e}; again" if attempt < 4 else f"  {target.name}: {e}", flush=True)
            time.sleep(3 * (attempt + 1))
    raise SystemExit(f"could not download {url}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command")
    ap.add_argument("out", type=Path)
    ap.add_argument("--reads", type=int, default=300_000)
    ap.add_argument("--store", type=Path, help="folder for the reference (default: OUT_FOLDER/references)")
    a = ap.parse_args()
    out = a.out.resolve()
    (out / "reads").mkdir(parents=True, exist_ok=True)

    def run(*args):
        r = subprocess.run([a.command, "--config", out / "user.yaml", *args], cwd="/", stdin=subprocess.DEVNULL,
                           capture_output=True, text=True)
        if r.returncode not in (0, 75):
            raise SystemExit(f"stopped ({r.returncode})\n{r.stdout[-3000:]}\n{r.stderr[-1500:]}")
        return r
    (out / "user.yaml").write_text(f'reference_store: "{a.store or out / "references"}"\n')
    print("fetching the first reads", flush=True)
    jobs = []
    for sample, (accession, _) in RUNS.items():
        folder = f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{accession[:6]}/0{accession[-2:]}/{accession}"
        jobs += [(f"{folder}/{accession}_{m}.fastq.gz", out / "reads" / f"{sample}_R{m}.fastq.gz", a.reads) for m in (1, 2)]
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lambda j: j[1].exists() or first_reads(*j), jobs))
    spec = {"contract_version": 1, "name": "YeastGlucose", "library_type": "bulk", "client": "public_example",
            "samples": [{"id": s, "r1": str(out / "reads" / f"{s}_R1.fastq.gz"), "r2": str(out / "reads" / f"{s}_R2.fastq.gz")}
                        for s in RUNS],
            "reference": {"kind": "catalog", "package": "yeast_ensembl_112"}}
    (out / "spec.json").write_text(json.dumps(spec, indent=1))
    project = Path(json.loads(run("--projects-dir", out / "projects", "--create-project", out / "spec.json").stdout)["project_dir"])
    print("analysing", flush=True)
    decisions, asked = {"contract_version": 1, "answers": {}}, []
    while run("--headless-run", project).returncode == 75:
        q = json.loads((project / "headless" / "status.json").read_text())["decision_request"]
        asked.append(q["key"])
        if len(asked) > 10:
            raise SystemExit(f"unexpected questions: {asked}")
        value = {"quality_gate.trimming": 0, "design.confirm": {
            "columns": ["condition"], "formula": "~ condition", "reference": "HighGlucose",
            "rows": {s: {"condition": c} for s, (_, c) in RUNS.items()}}}.get(q["key"], True)
        decisions["answers"][q["key"]] = {"value": value, "fingerprint": q["fingerprint"], "answered_by": "public_example",
                                          "answered_at": time.strftime("%Y-%m-%dT%H:%M:%S+00:00", time.gmtime())}
        (project / "headless" / "decisions.json").write_text(json.dumps(decisions))
    table = project / "results" / "deseq2" / "condition_LowGlucose_vs_HighGlucose" / "full_results.tsv"
    with open(table) as f:
        genes = {r["gene_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    print(f"\n{len(genes)} genes tested; up {sum(r['regulation'] == 'up' for r in genes.values())}, "
          f"down {sum(r['regulation'] == 'down' for r in genes.values())} in low glucose\n\ngene   log2FC   padj       call")
    for name, gene in EXPECTED_UP.items():
        r = genes.get(gene)
        print(f"{name:5}  " + (f"{float(r['log2FoldChange']):+6.2f}   {r['padj'] if r['padj'] == 'NA' else format(float(r['padj']), '.1e'):9}  {r['regulation']}" if r else "too few reads to be tested"))
    print(f"\nquestions answered: {', '.join(asked)}\nreport: {project / 'reports' / 'final_pipeline_report.html'}")


if __name__ == "__main__":
    main()
