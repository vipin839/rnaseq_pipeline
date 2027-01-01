"""Parts of the report that explain the analysis: the summary, the gene explorer, the methods text, the decisions."""
import csv
import gzip
import html
import json
import re
from pathlib import Path

from . import PACKAGE_DIR, __version__

MAX_ROWS = 400_000            # result rows inside the report; above this only the significant genes are included
MAX_COUNTS = 1_500_000        # single normalized counts inside the report

# Checked against the Crossref record of each DOI on 2026-12-31.
CITATIONS = {
    "fastqc": "Andrews S. FastQC: a quality control tool for high throughput sequence data. Babraham Bioinformatics "
              "(2010). https://www.bioinformatics.babraham.ac.uk/projects/fastqc/",
    "multiqc": "Ewels P, et al. MultiQC: summarize analysis results for multiple tools and samples in a single report. "
               "Bioinformatics 32:3047-3048 (2016). https://doi.org/10.1093/bioinformatics/btw354",
    "fastp": "Chen S, et al. fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics 34:i884-i890 (2018). "
             "https://doi.org/10.1093/bioinformatics/bty560",
    "hisat2": "Kim D, et al. Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. "
              "Nature Biotechnology 37:907-915 (2019). https://doi.org/10.1038/s41587-019-0201-4",
    "samtools": "Danecek P, et al. Twelve years of SAMtools and BCFtools. GigaScience 10:giab008 (2021). "
                "https://doi.org/10.1093/gigascience/giab008",
    "infer_experiment.py": "Wang L, et al. RSeQC: quality control of RNA-seq experiments. Bioinformatics 28:2184-2185 "
                           "(2012). https://doi.org/10.1093/bioinformatics/bts356",
    "stringtie": "Kovaka S, et al. Transcriptome assembly from long-read RNA-seq alignments with StringTie2. "
                 "Genome Biology 20:278 (2019). https://doi.org/10.1186/s13059-019-1910-1",
    "featureCounts": "Liao Y, et al. featureCounts: an efficient general purpose program for assigning sequence reads "
                     "to genomic features. Bioinformatics 30:923-930 (2014). "
                     "https://doi.org/10.1093/bioinformatics/btt656",
    "DESeq2": "Love MI, et al. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. "
              "Genome Biology 15:550 (2014). https://doi.org/10.1186/s13059-014-0550-8",
    "apeglm": "Zhu A, et al. Heavy-tailed prior distributions for sequence count data: removing the noise and "
              "preserving large differences. Bioinformatics 35:2084-2092 (2019). "
              "https://doi.org/10.1093/bioinformatics/bty895",
}


def esc(x):
    """Text for HTML; control characters (also those that steer a terminal) are removed."""
    text = re.sub(r"[\x00-\x08\x0b-\x1f\x7f-\x9f]", "", "" if x is None else str(x))
    return html.escape(text, quote=True)


def asset(name):
    return (PACKAGE_DIR / "report" / name).read_text(encoding="utf-8")


def _rows(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def number(text):
    """A value as the report shows it: six significant digits, None for NA."""
    if text in ("", "NA", "NaN", "nan", None):
        return None
    return float(f"{float(text):.6g}")


def groups(project):
    """[(biological sample, group, [runs])] in the order of the count matrix."""
    d = project.state.get("design") or {}
    f = project.path("counts", "sample_metadata.tsv")
    if not f.exists():
        return []
    main = d.get("variable_of_interest")
    out = []
    for r in _rows(f):
        sid = next(iter(r.values()))
        out.append((sid, r.get(main) or "", (d.get("sample_runs") or {}).get(sid) or [sid]))
    return out


def gene_names(gtf):
    """{gene ID: name} from the annotation, where it gives a name that differs from the ID."""
    names = {}
    if not gtf or not Path(gtf).is_file():
        return names
    with (gzip.open if str(gtf).endswith(".gz") else open)(gtf, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if "gene_name \"" in line:
                gid, name = re.search(r'gene_id "([^"]+)"', line), re.search(r'gene_name "([^"]+)"', line)
                if gid and name and gid.group(1) != name.group(1):
                    names.setdefault(gid.group(1), name.group(1))
    return names


def explorer_data(project, summary, names=None):
    """Everything the gene explorer shows, read from the result tables. The report check builds it again."""
    who = groups(project)
    contrasts, total, genes = [], 0, set()
    tables = {n: _rows(project.path("results", "deseq2", n, "full_results.tsv")) for n in summary.get("contrasts", {})}
    small = sum(map(len, tables.values())) <= MAX_ROWS
    for name, c in (summary.get("contrasts") or {}).items():
        rows = [[r["gene_id"], number(r["baseMean"]), number(r["log2FoldChange"]), number(r["pvalue"]),
                 number(r["padj"]), r["regulation"]] for r in tables[name] if small or r["regulation"] != "ns"]
        total += len(rows)
        genes.update(r[0] for r in rows)
        contrasts.append({"name": name, "num": c["numerator"], "den": c["denominator"], "rows": rows,
                          "meaning": f"A positive value means more in {c['numerator']}, a negative one more in "
                                     f"{c['denominator']}." + ("" if small else " Only significant genes are listed "
                                                               "here; the complete table is a separate file.")})
    counts = None
    f = project.path("results", "deseq2", "normalized_counts.tsv")
    if f.exists() and len(genes) * max(1, len(who)) <= MAX_COUNTS:
        with open(f, encoding="utf-8") as fh:
            head = fh.readline().rstrip("\n").split("\t")[1:]
            order = [head.index(s) for s, _, _ in who]
            counts = {}
            for line in fh:
                cells = line.rstrip("\n").split("\t")
                if cells[0] in genes:
                    counts[cells[0]] = [number(cells[1 + i]) for i in order]
    return {"contrasts": contrasts, "samples": [{"id": s, "group": g} for s, g, _ in who], "counts": counts,
            "symbols": {g: n for g, n in sorted((names or {}).items()) if g in genes}}


def embed(data):
    """JSON that cannot end the script element or start another one, whatever the gene names contain."""
    text = json.dumps(data, separators=(",", ":"), ensure_ascii=True, allow_nan=False)
    return text.replace("&", "\\u0026").replace("<", "\\u003c").replace(">", "\\u003e")


def embedded(report_text):
    m = re.search(r"<script type='application/json' id='gene-data'>(.*?)</script>", report_text, re.S)
    return json.loads(m.group(1)) if m else None


def fate(project, summary, name, alpha):
    """How many genes went through each step of one comparison: [(what, number, explanation)]."""
    rows = _rows(project.path("results", "deseq2", name, "full_results.tsv"))
    p_na = sum(number(r["pvalue"]) is None for r in rows)
    padj_na = sum(number(r["padj"]) is None for r in rows) - p_na
    below = sum((number(r["padj"]) if number(r["padj"]) is not None else 1) < alpha for r in rows)
    both = sum(r["regulation"] != "ns" for r in rows)
    total = summary.get("genes_input") or 0
    return [
        ("Genes in the annotation", total, "every gene that was counted, also with 0 reads"),
        ("Too few reads to test", total - len(rows), "removed by the low-count filter before testing"),
        ("Tested", len(rows), "compared between the two groups"),
        ("Without a p-value", p_na, "all counts are 0, or one sample has an extreme count (marked NA)"),
        ("Without an adjusted p-value", padj_na, "too few reads for a useful test in this comparison (marked NA)"),
        ("Adjusted p-value below the limit", below, f"below {alpha}, whatever the size of the change"),
        ("Significant", both, "also changed by at least the chosen amount")]


def explorer_html():
    return """<div class='tools js-only' role='group' aria-label='Choose genes'>
<label>Comparison <select id='gene-contrast'></select></label>
<label>Gene ID or name <input id='gene-search' type='search' autocomplete='off'></label>
<label>Call <select id='gene-call'><option value=''>all genes</option><option value='sig'>significant</option>
<option value='up'>up</option><option value='down'>down</option><option value='ns'>not significant</option>
<option value='na'>no adjusted p-value</option></select></label>
<label>Rows <select id='gene-size'><option>25</option><option>50</option><option>100</option></select></label>
<button type='button' id='gene-reset'>Show all</button>
<button type='button' id='gene-download'>Save these genes (.tsv)</button></div>
<details class='js-only'><summary>Try other limits (exploration only)</summary><div class='tools'>
<label>Adjusted p-value below <input id='gene-p' inputmode='decimal' size='8'></label>
<label>Change of at least (log2) <input id='gene-fc' inputmode='decimal' size='8'></label></div></details>
<p id='gene-what-if' class='banner' hidden>Exploration only: this list uses your own limits. The calls &quot;up&quot; and
&quot;down&quot; and all numbers in this report still use the limits set before the analysis.</p>
<div class='js-only'><p id='gene-count' role='status' aria-live='polite'></p>
<div class='scroll' tabindex='0' role='region' aria-label='Genes'><table id='gene-table'></table></div>
<p><button type='button' id='gene-prev'>Previous</button> <button type='button' id='gene-next'>Next</button></p>
<div id='gene-detail' class='scroll' tabindex='-1'></div></div>
<noscript><p>Searching needs JavaScript. All genes are in the tables linked under each comparison; the most strongly
changed ones are listed there.</p></noscript>"""


def methods(project, cfg, summary, manifest):
    """(paragraph, [citations]) with the versions, settings and decisions of this analysis."""
    s, v = project.state, dict(manifest.get("tool_versions") or {})
    rp = manifest.get("r_packages") or {}
    ref, strand = s.get("reference") or {}, s.get("strandedness") or {}
    d, used = s.get("design") or {}, ["fastqc", "multiqc"]
    who = groups(project)
    paired = s.get("read_type") == "paired"
    text = [f"Bulk RNA-seq reads ({'paired-end' if paired else 'single-end'}, "
            f"{sum(len(r) for _, _, r in who)} sequencing run(s) from {len(who)} biological samples) were analysed with "
            f"bulk-rnaseq-pipeline {__version__}. Read quality was assessed with FastQC {v.get('fastqc')} and MultiQC "
            f"{v.get('multiqc')}."]
    if any(r.get("trimmed") for r in project.samples.values()):
        f = cfg["fastp_parameters"]
        text.append(f"Adapters and low-quality ends were removed with fastp {v.get('fastp')} (minimum base quality "
                    f"{f.get('qualified_quality_phred')}, minimum length {f.get('length_required')} nt"
                    + (f", cut where the mean quality of {f.get('cut_right_window_size')} bases falls below "
                       f"{f.get('cut_right_mean_quality')}" if f.get("cut_right") else "") + ").")
        used.append("fastp")
    else:
        text.append("Reads were not trimmed.")
    text.append(f"Reads were aligned to {ref.get('organism') or 'the reference genome'} {ref.get('assembly')} with "
                f"HISAT2 {v.get('hisat2')}, using the splice sites of the annotation ({ref.get('annotation_release')}), "
                f"and sorted with samtools {v.get('samtools')}. The library type was {strand.get('value')} "
                f"({strand.get('source')}).")
    used += ["hisat2", "samtools"] + (["infer_experiment.py"] if str(strand.get("source", "")).startswith("RSeQC") else [])
    fc = cfg["featurecounts_parameters"]
    text.append(f"{'Read pairs' if paired else 'Reads'} were counted per gene with featureCounts "
                f"{v.get('featureCounts')} (feature {fc.get('feature_type')}, attribute {fc.get('attribute')}).")
    used.append("featureCounts")
    if cfg["stringtie_parameters"].get("enabled", True):
        text.append(f"Transcript abundance (TPM) was estimated separately with StringTie {v.get('stringtie')}; it was "
                    "not used for testing.")
        used.append("stringtie")
    mc = cfg["min_count_filter"]
    text.append(f"Genes with at least {mc['min_count']} counts in at least {summary.get('min_samples_filter')} samples "
                f"were tested with DESeq2 {rp.get('DESeq2')} in R {manifest.get('r_version')} (design {d.get('formula')}; "
                "Wald test). Comparisons: " + "; ".join(f"{a} relative to {b}" for a, b in d.get("contrasts") or []) + ". "
                "P-values were adjusted by the Benjamini-Hochberg method. Genes with an adjusted p-value below "
                f"{cfg['alpha']} and an absolute log2 fold change (not shrunk) of at least {cfg['log2fc_threshold']} "
                "were called differentially expressed.")
    used.append("DESeq2")
    shrunk = {c.get("shrinkage") for c in (summary.get("contrasts") or {}).values()} - {None, "none"}
    if shrunk:
        names = [f"apeglm {rp.get('apeglm')}" if x == "apeglm" else f"the '{x}' prior of DESeq2" for x in sorted(shrunk)]
        text.append(f"Fold changes shrunk with {' and '.join(names)} were used for ranking and display only.")
        used += ["apeglm"] if "apeglm" in shrunk else []
    if any(r.get("pilot_max_reads") for r in project.samples.values()):
        text.append("ONLY A SUBSET OF THE READS WAS ANALYSED (pilot mode); these results are not for publication.")
    return " ".join(text), [CITATIONS[k] for k in used]


def decisions(project):
    """[(question, answer, basis)] of everything a person decided."""
    s = project.state
    q, st, d = s.get("qc_decision") or {}, s.get("strandedness") or {}, s.get("design") or {}
    left = [f"{k}: {r.get('fail_reason') or 'not selected'}" for k, r in project.samples.items()
            if k not in project.active_samples()]
    lib = s.get("library_declaration") or {}
    return [("Bulk RNA-seq?", "yes" if lib else "not recorded",
             f"stated by the {lib['source']} on {lib['declared_at'][:10]}; " + "; ".join(lib.get("evidence") or [])
             if lib else "this project was made by an older version, which did not ask"),
            ("Which samples are used?", f"{len(project.active_samples())} of {len(project.samples)}",
             "; ".join(left) or "no sample was left out"),
            ("Trim the reads?", {"trim": "yes", "skip": "no"}.get(q.get("decision"), q.get("decision")),
             f"the quality check recommended: {q.get('recommended')}"),
            ("Which reference?", (s.get("reference") or {}).get("label"),
             "genome and annotation versions differ; accepted by the user" if (s.get("reference") or {}).get(
                 "override_compatibility") else "genome and annotation belong together"),
            ("Strandedness of the library?", st.get("value"), f"{st.get('source')}, confidence: {st.get('confidence')}"),
            ("Which groups are compared?", "; ".join(f"{a} compared with {b}" for a, b in d.get("contrasts") or []),
             f"model {d.get('formula')}; confirmed {d.get('confirmed_at')}")]
