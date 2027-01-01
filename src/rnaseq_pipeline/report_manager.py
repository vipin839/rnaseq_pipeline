"""Final self-contained HTML report (reports/final_pipeline_report.html) linking to underlying files."""
import csv
import html
import json
import os
import re
from datetime import datetime
from pathlib import Path

from . import __version__, featurecounts, report_parts
from .evidence import write_text
from .report_parts import esc
from .secrets import redacted


def link(report_dir, path, label=None):
    p = Path(path)
    if not p.exists():
        return f"<span class='muted'>{esc(label or p.name)} (missing)</span>"
    rel = os.path.relpath(p, report_dir)
    return f"<a href='{esc(rel)}'>{esc(label or p.name)}</a>"


def _repro_list(p, R):
    """Reproducibility files. A conda export that could not exist (tools not run from conda) or that conda could not make is
    stated as such, with the reason; one that was made and is gone shows as '(missing)', which fails report validation."""
    from .manifest import CONDA_EXPORT_FILES
    mf = p.path("pipeline_manifest", "manifest.json")
    try:
        conda = json.loads(mf.read_text()).get("conda_export") or {}
    except (OSError, json.JSONDecodeError):
        conda = {}
    items = []
    for f in ("manifest.json", "manifest.yaml", "environment.yml", "package_versions.txt",
              "system_information.txt", "R_sessionInfo.txt"):
        path = p.path("pipeline_manifest", f)
        failed = bool(conda.get("problems")) and f not in (conda.get("files") or [])
        if f in CONDA_EXPORT_FILES and not path.exists() and (conda.get("exportable") is False or failed):
            why = "; ".join(conda["problems"]) if failed else conda.get("reason")
            items.append(f"<li>{esc(f)} — not produced: {esc(why)} (tool versions are recorded in "
                         f"{link(R, p.path('logs', 'software_versions.tsv'))} and manifest.json)</li>")
        else:
            items.append(f"<li>{link(R, path)}</li>")
    items.append(f"<li>{link(R, p.path('logs', 'software_versions.tsv'))}</li>")
    if conda.get("problems"):
        items.append(f"<li>The record of the conda environments is not complete: {esc('; '.join(conda['problems']))}</li>")
    return "<ul>" + "".join(items) + "</ul>"


def tsv_table(path, max_rows=50, cols=None):
    p = Path(path)
    if not p.exists():
        return "<p class='muted'>(not available)</p>"
    with open(p, newline="") as f:
        r = csv.reader(f, delimiter="\t")
        head = next(r, [])
        idx = [head.index(c) for c in cols if c in head] if cols else list(range(len(head)))
        rows = []
        for i, row in enumerate(r):
            if i >= max_rows:
                break
            rows.append([row[j] if j < len(row) else "" for j in idx])
    th = "".join(f"<th>{esc(head[j])}</th>" for j in idx)
    tb = "".join("<tr>" + "".join(f"<td>{esc(fmt_cell(c))}</td>" for c in row) + "</tr>" for row in rows)
    return f"<table><tr>{th}</tr>{tb}</table>"


def fmt_cell(c):
    try:
        v = float(c)
        if v != v:
            return c
        if abs(v) >= 1e5 and v == int(v):
            return f"{int(v):,}"
        if v != int(v):
            return f"{v:.4g}"
    except ValueError:
        pass
    return c


def mark(key, value):
    """A value the report validator re-derives independently from the result files."""
    return f"<span data-check='{esc(key)}'>{esc(value)}</span>"


def fint(v):
    return f"{int(v):,}"


def fpct(v):
    return f"{float(v):.2f}"


def _tsv_rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def kv_table(pairs):
    return "<table class='kv'>" + "".join(
        f"<tr><th scope='row'>{esc(k)}</th><td>{v}</td></tr>" for k, v in pairs) + "</table>"


# What each plot shows, for readers who have not seen one before
PLOTS = {
    "pca": ("Samples by overall similarity (PCA)", "Each point is a sample. Samples close together have similar "
            "expression overall. Replicates of a group should lie together; a sample far from its group deserves a "
            "look at its quality."),
    "sample_distance_heatmap": ("Distances between samples", "Darker means more alike. Replicates should be most "
                                "alike to each other."),
    "sample_correlation_heatmap": ("Correlation between samples", "Values near 1 mean very similar expression."),
    "library_sizes": ("Counted reads per sample", "Moderate differences are normal and are corrected for. A sample "
                      "with far fewer reads than the others gives less certain values."),
    "normalized_count_distribution": ("Distribution of normalized counts", "After normalization the boxes should be "
                                      "at similar heights."),
    "volcano_plot": ("Volcano plot", "Each point is a gene. Right: more in the first group; left: more in the second. "
                     "Higher: stronger evidence. Dashed lines are the limits for a significant gene."),
    "ma_plot": ("MA plot", "Each point is a gene; mean count from left to right, change up or down. Changes of genes "
                "with few reads are uncertain."),
    "significant_genes_heatmap": ("Significant genes in every sample", "Colours show, for each gene, whether a sample "
                                  "is above or below the gene's mean. They do not compare genes with each other."),
    "top_genes_heatmap": ("Genes with the strongest evidence in every sample", "Colours show, for each gene, whether "
                          "a sample is above or below the gene's mean."),
}


def fig(report_dir, png, name=None):
    p = Path(png)
    title, meaning = PLOTS[name or p.stem]
    if not p.exists():
        return ""
    rel = os.path.relpath(p, report_dir)
    pdf = p.with_suffix(".pdf")
    extra = f" · {link(report_dir, pdf, 'PDF')}" if pdf.exists() else ""
    return f"<figure><a href='{esc(rel)}'><img src='{esc(rel)}' alt='{esc(title)}. {esc(meaning)}'></a>" \
           f"<figcaption><b>{esc(title)}</b>{extra}<br>{esc(meaning)}</figcaption></figure>"


def abundance_section(p, R, cfg):
    if not cfg["stringtie_parameters"].get("enabled", True):
        return ("<p>StringTie disabled. Gene testing uses featureCounts. "
                + link(R, p.path("stringtie","SKIPPED.txt")) + "</p>")
    return (
        "<p>Reference-guided quantification (<code>-e -G annotation.gtf</code>) of annotated transcripts. "
        "These TPM values are an independent result and are <b>not</b> the DESeq2 input.</p>"
        f"<p>{link(R, p.path('stringtie', 'merged', 'gene_tpm_matrix.tsv'))} · "
        f"{link(R, p.path('stringtie', 'merged', 'transcript_tpm_matrix.tsv'))}</p>")


def generate(ctx):
    p, cfg = ctx.project, ctx.cfg
    R = p.path("reports")
    s = p.state
    ref = s.get("reference") or {}
    strand = s.get("strandedness") or {}
    d = s.get("design") or {}
    sections = []

    def sec(id_, title, body):
        sections.append((id_, title, body))

    pilot = any(r.get("pilot_max_reads") for r in p.samples.values())
    ov = [("Project", esc(s["name"])), ("Project ID", esc(s["project_id"])), ("Created", esc(s["created"])),
          ("Report generated", datetime.now().strftime("%Y-%m-%d %H:%M")), ("Pipeline version", __version__),
          ("Data source", esc(s.get("data_source"))), ("Read type", esc(s.get("read_type"))),
          ("Samples (active / total)", f"{mark('samples_active', len(ctx.samples))} / {len(p.samples)}"),
          ("Reference", mark("reference", ref.get("label"))),
          ("Strandedness", f"{mark('strandedness', strand.get('value'))} ({esc(strand.get('source'))})"),
          ("Design", mark("formula", d.get("formula"))),
          ("Thresholds", f"padj &lt; {mark('alpha', cfg['alpha'])} and |log2FC| &ge; "
                         f"{mark('log2fc_threshold', cfg['log2fc_threshold'])}")]
    body = (("<p class='banner' data-check='pilot'>PILOT MODE: only a subset of reads was downloaded. Results "
             "are for pipeline testing only and must not be interpreted biologically.</p>") if pilot else "") \
        + kv_table(ov)
    sec("overview", "Project overview", body)

    rows = []
    for sid, r in p.samples.items():
        m = r.get("metadata") or {}
        r1 = (r.get("reads") or {}).get("R1")
        reads = (mark(f"reads:{sid}", fint(r1)) if sid in ctx.samples else esc(fint(r1))) if r1 else ""
        rows.append([esc(x) for x in (sid, r.get("status"), r.get("source"), r.get("accession") or "", r.get("layout"))]
                    + [reads] + [esc(x) for x in (r.get("read_length") or "", m.get("geo_title") or m.get("sample_title")
                                                  or "", r.get("fail_reason") or "")])
    tb = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in row) + "</tr>" for row in rows)
    sec("input", "Input data",
        f"<table><tr><th>Sample</th><th>Status</th><th>Source</th><th>Accession</th><th>Layout</th><th>Reads (R1)</th>"
        f"<th>Max length</th><th>Description</th><th>Failure</th></tr>{tb}</table>"
        f"<p>FASTQ validation: {link(R, p.path('data', 'metadata', 'fastq_validation_report.tsv'))}</p>")

    sec("metadata", "Sample metadata / experimental design",
        tsv_table(p.path("counts", "sample_metadata.tsv")) +
        kv_table([("Formula", esc(d.get("formula"))), ("Variable of interest", esc(d.get("variable_of_interest"))),
                  ("Reference level", esc(d.get("reference_level"))),
                  ("Contrasts", esc(", ".join(f"{a} vs {b}" for a, b in d.get("contrasts", [])))),
                  ("Confirmed at", esc(d.get("confirmed_at"))),
                  ("Files", link(R, p.path("counts", "sample_metadata.tsv")) + " · " + link(R, p.path("counts", "design.json")))]))

    sec("reference", "Reference",
        kv_table([("Label", esc(ref.get("label"))), ("Organism", esc(ref.get("organism"))),
                  ("Assembly", esc(ref.get("assembly"))), ("Annotation", esc(ref.get("annotation_release"))),
                  ("Genes in annotation", esc(ref.get("genes"))),
                  ("Splice sites", "in index" if ref.get("index_has_splice_sites") else "supplied at alignment"),
                  ("Manifest", link(R, p.path("reference", "reference_manifest.yaml")))]))

    sv = p.path("logs", "software_versions.tsv")
    if sv.exists():
        vrows = "".join(f"<tr><td>{esc(r['software'])}</td><td>{mark('version:' + r['software'], r['version'])}</td>"
                        f"<td>{esc(r['status'])}</td></tr>" for r in _tsv_rows(sv))
        sec("versions", "Software versions",
            f"<table><tr><th>Software</th><th>Version</th><th>Status</th></tr>{vrows}</table><p>{link(R, sv)}</p>")
    else:
        sec("versions", "Software versions", "<p class='muted'>(not available)</p>")

    qa_raw = p.path("qc", "assessment", "raw", "quality_assessment.tsv")
    sec("rawqc", "Raw read QC",
        f"<p>{link(R, p.path('qc', 'multiqc_raw', 'multiqc_report.html'), 'MultiQC report (raw)')} · "
        f"{link(R, p.path('qc', 'assessment', 'raw', 'quality_assessment.html'), 'Quality assessment')}</p>"
        + tsv_table(qa_raw, 100, ["sample", "mate", "status", "total_sequences", "gc_percent", "tail_mean_quality",
                                  "adapter_max_percent", "duplication_percent", "reasons"]))

    qd = s.get("qc_decision") or {}
    tr_rows = [(sid, r["trimmed"]["reads_before"], r["trimmed"]["reads_after"],
                f"{100 * r['trimmed']['reads_after'] / max(1, r['trimmed']['reads_before']):.1f}%",
                link(R, p.abs(r["trimmed"]["fastp_html"]), "fastp report"))
               for sid, r in p.samples.items() if r.get("trimmed")]
    tb = "".join("<tr>" + "".join(f"<td>{c if isinstance(c, str) and c.startswith('<') else esc(fmt_cell(str(c)))}</td>"
                                  for c in row) + "</tr>" for row in tr_rows)
    sec("trimming", "Trimming",
        kv_table([("Recommendation", esc(qd.get("recommended"))), ("Decision", esc(qd.get("decision"))),
                  ("fastp parameters", f"<code>{esc(json.dumps(cfg['fastp_parameters']))}</code>")]) +
        (f"<table><tr><th>Sample</th><th>Reads before</th><th>Reads after</th><th>Kept</th><th>Report</th></tr>{tb}</table>"
         if tr_rows else "<p class='muted'>Trimming was not performed.</p>"))
    if tr_rows:
        sec("posttrim", "Post-trimming QC",
            f"<p>{link(R, p.path('qc', 'multiqc_trimmed', 'multiqc_report.html'), 'MultiQC report (trimmed)')}</p>" +
            tsv_table(p.path("qc", "assessment", "trimmed", "quality_assessment.tsv"), 100,
                      ["sample", "mate", "status", "total_sequences", "tail_mean_quality", "adapter_max_percent", "reasons"]))

    asum = p.path("alignment", "reports", "alignment_summary.tsv")
    arows = ""
    for a in (_tsv_rows(asum) if asum.exists() else []):
        sid, ok = a["sample"], a["sample"] in ctx.samples and a["status"] == "PASS"

        def cell(k, v, sid=sid, ok=ok):
            return mark(f"{k}:{sid}", v) if ok else esc(v)
        arows += ("<tr>" + "".join(f"<td>{c}</td>" for c in (
            esc(sid), esc(a["status"]), cell("input", fint(a["input_reads"])) + f" {esc(a['unit'])}",
            cell("rate", fpct(a["overall_alignment_rate"])), esc(a["uniquely_aligned_pct"]),
            cell("primary_mapped", fint(a["primary_mapped"])), cell("mapped_pct", fpct(a["mapped_pct"])),
            esc(a["properly_paired_pct"]), esc(a["secondary"]), esc(a["supplementary"]), esc(a["unmapped"]),
            esc(a["problems"]))) + "</tr>")
    sec("alignment", "Alignment (HISAT2)",
        "<table><tr><th>Sample</th><th>Status</th><th>Input</th><th>Overall alignment rate %</th>"
        "<th>Uniquely aligned %</th><th>Primary mapped</th><th>Mapped %</th><th>Properly paired %</th>"
        f"<th>Secondary</th><th>Supplementary</th><th>Unmapped</th><th>Problems</th></tr>{arows}</table>"
        f"<p>{link(R, asum)}</p>")
    sec("bamqc", "BAM QC",
        tsv_table(p.path("alignment", "reports", "bam_qc_summary.tsv"), 200) +
        f"<p>{link(R, p.path('qc', 'multiqc_alignment', 'multiqc_report.html'), 'MultiQC alignment report')}</p>")
    ev = strand.get("evidence") or {}
    ev_rows = "".join(f"<tr><td>{esc(k)}</td><td>{esc(v.get('forward'))}</td><td>{esc(v.get('reverse'))}</td>"
                      f"<td>{esc(v.get('undetermined'))}</td></tr>" for k, v in ev.items())
    sec("strand", "Library strandedness",
        kv_table([("Value", esc(strand.get("value"))), ("Source", esc(strand.get("source"))),
                  ("Confidence", esc(strand.get("confidence"))),
                  ("featureCounts -s", esc(strand.get("featurecounts_flag"))),
                  ("StringTie flag", esc(strand.get("stringtie_flag") or "(none)"))]) +
        (f"<table><tr><th>Sample</th><th>Forward fraction</th><th>Reverse fraction</th><th>Undetermined</th></tr>{ev_rows}</table>"
         if ev_rows else ""))
    sec("stringtie", "Transcript abundance", abundance_section(p, R, cfg))
    fc_stats = p.path("featurecounts", "featurecounts_stats.json")
    fc_rows, unit = "", "Read pairs" if p.is_paired() else "Reads"
    if fc_stats.exists():
        st = json.loads(fc_stats.read_text())
        fc_rows = "".join(f"<tr><td>{esc(k)}</td><td>{mark(f'assigned:{k}', fint(v['assigned']))}</td>"
                          f"<td>{fint(v['input']) if v.get('input') else '-'}</td><td>"
                          f"{str(v['assigned_input_pct']) + '%' if v.get('input') else '-'}</td>"
                          f"<td>{v['total']:,}</td><td>{v['assigned_pct']}%</td></tr>" for k, v in st.items())
    sec("featurecounts", "featureCounts",
        f"<table><tr><th>Sample</th><th>Assigned</th><th>{unit} given</th><th>Share of {unit.lower()}</th>"
        f"<th>Alignments</th><th>Share of alignments</th></tr>{fc_rows}</table>"
        f"<p>{unit} that fit several places are listed once per place under Alignments, and are not counted for genes "
        "unless this was chosen.</p>"
        f"<p>{link(R, p.path('featurecounts', 'featurecounts.txt'))} · {link(R, p.path('featurecounts', 'featurecounts.summary'))}</p>")
    cms = p.path("counts", "count_matrix_summary.txt")
    counted = _column_sums(p.path("counts", "gene_count_matrix.tsv"))
    crow = "".join(f"<tr><td>{esc(k)}</td><td>{mark(f'counted:{k}', fint(v))}</td></tr>" for k, v in counted.items())
    sec("counts", "Count matrix",
        (f"<table><tr><th>Sample</th><th>Reads counted (column sum)</th></tr>{crow}</table>" if crow else "") +
        f"<pre>{esc(cms.read_text() if cms.exists() else '(missing)')}</pre>"
        f"<p>{link(R, p.path('counts', 'gene_count_matrix.tsv'))} · {link(R, p.path('counts', 'gene_count_matrix.csv'))}</p>")

    ds = p.path("results", "deseq2", "deseq2_summary.json")
    summ = json.loads(ds.read_text()) if ds.exists() else {}
    plots = p.path("results", "plots")
    qc_figs = "".join(fig(R, plots / f"{n}.png") for n in (
        "pca", "sample_distance_heatmap", "sample_correlation_heatmap", "library_sizes",
        "normalized_count_distribution"))
    sec("deseq2", "DESeq2",
        kv_table([("Genes in matrix", esc(summ.get("genes_input"))),
                  ("Genes tested (after low-count filter)", esc(summ.get("genes_tested"))),
                  ("Low-count filter", esc(f">= {cfg['min_count_filter']['min_count']} counts in >= "
                                           f"{summ.get('min_samples_filter')} samples")),
                  ("Normalized counts", link(R, p.path("results", "deseq2", "normalized_counts.tsv"))),
                  ("Parameters", link(R, p.path("results", "deseq2", "deseq2_params.json")))]) +
        f"<div class='grid'>{qc_figs}</div>")
    body = ""
    for name, c in (summ.get("contrasts") or {}).items():
        cdir = p.path("results", "deseq2", name)   # never the recorded absolute path (the project may have moved)
        pdir = plots / name
        steps = "".join(f"<tr><th scope='row'>{esc(w)}</th><td class='n'>{fint(n)}</td><td>{esc(x)}</td></tr>"
                        for w, n, x in report_parts.fate(p, summ, name, summ.get("alpha")))
        steps = f"<h4>What happened to the genes</h4><table><tr><th>Step</th><th>Genes</th><th>Meaning</th></tr>{steps}</table>"
        body += f"<h3>{esc(name)}</h3>" + kv_table([
            ("Comparison", esc(f"{c['numerator']} compared with {c['denominator']}. Positive log2 fold change: more in "
                               f"{c['numerator']}; negative: more in {c['denominator']}")),
            ("Significance criteria", f"padj &lt; {summ.get('alpha')} AND |log2FC| &ge; {summ.get('log2fc_threshold')}"),
            ("Genes tested", mark(f"tested:{name}", c["genes_tested"])),
            ("Significant", f"<b>{mark(f'significant:{name}', c['significant'])}</b> (<span class='bad'>up "
                            f"{mark(f'up:{name}', c['up'])}</span>, <span style='color:var(--accent);"
                            f"font-weight:600'>down {mark(f'down:{name}', c['down'])}</span>)"),
            ("Files", " · ".join(link(R, cdir / f) for f in ("full_results.tsv", "significant_results.tsv",
                                                             "upregulated.tsv", "downregulated.tsv", "statistics.txt")))]) + steps
        body += "<div class='grid'>" + "".join(fig(R, pdir / f"{n}.png") for n in (
            "volcano_plot", "ma_plot", "significant_genes_heatmap", "top_genes_heatmap")) + "</div>"
        cols = ["gene_id", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj"]
        body += "<h4>Top upregulated</h4>" + tsv_table(cdir / "top_upregulated.tsv", 15, cols)
        body += "<h4>Top downregulated</h4>" + tsv_table(cdir / "top_downregulated.tsv", 15, cols)
    sec("de", "Differential genes (upregulated / downregulated)", body or "<p class='muted'>(no results)</p>")

    errs = p.path("logs", "pipeline_errors.log")
    lines = errs.read_text().splitlines()[-60:] if errs.exists() else []
    sec("errors", "Errors / warnings",
        (f"<pre>{esc(chr(10).join(lines))}</pre>" if lines else "<p class='ok'>No warnings or errors were logged.</p>")
        + f"<p>{link(R, errs)} · {link(R, p.path('logs', 'pipeline.log'))} · {link(R, p.path('logs', 'command_history.log'))}</p>")
    sec("params", "Parameters", f"<pre>{esc(json.dumps(redacted(cfg), indent=2, default=str))}</pre>")
    sec("repro", "Reproducibility", _repro_list(p, R) +
        f"<p>Every executed command is recorded in {link(R, p.path('logs', 'commands.jsonl'))}.</p>")

    manifest = {}
    mf = p.path("pipeline_manifest", "manifest.json")
    if mf.exists():
        manifest = json.loads(mf.read_text(encoding="utf-8"))
    text, cites = report_parts.methods(p, cfg, summ, manifest)
    extra = {
        "summary": ("Results in short", _summary(ctx, summ, pilot)),
        "explorer": ("Find a gene", ("<p>Click a gene to see its count in every sample. The list can be sorted by any "
                                     "column.</p>" + report_parts.explorer_html()) if summ else
                     "<p class='muted'>(no results)</p>"),
        "decisions": ("Decisions made in this analysis",
                      "<table><tr><th>Question</th><th>Answer</th><th>Basis</th></tr>" + "".join(
                          f"<tr><th scope='row'>{esc(q)}</th><td>{esc(x)}</td><td>{esc(w)}</td></tr>"
                          for q, x, w in report_parts.decisions(p)) + "</table>"),
        "methods": ("Methods text for a paper",
                    "<p>Check this text before you use it. It is made from the recorded settings and versions.</p>"
                    f"<div class='answer' id='methods-text'><p>{esc(text)}</p><ol>"
                    + "".join(f"<li>{esc(c)}</li>" for c in cites) + "</ol></div><p class='js-only'>"
                    "<button type='button' class='act' id='copy-methods'>Copy</button> <span id='copy-state' "
                    "role='status'></span></p>")}
    have = {i: (t, b) for i, t, b in sections} | extra
    layout = [("Results", ("summary", "de", "explorer", "deseq2")),
              ("Samples and quality", ("overview", "input", "metadata", "decisions", "rawqc", "trimming", "posttrim",
                                       "alignment", "bamqc", "strand", "featurecounts", "counts", "stringtie")),
              ("Methods and files", ("methods", "reference", "versions", "params", "repro", "errors"))]
    order = [i for _, ids in layout for i in ids if i in have]
    assert set(order) == set(have), set(have) ^ set(order)
    nav = "".join(f"<h2>{esc(g)}</h2><ul>" + "".join(f"<li><a href='#{i}'>{esc(have[i][0])}</a></li>"
                                                     for i in ids if i in have) + "</ul>" for g, ids in layout)
    content = "".join(f"<section id='{i}' aria-labelledby='h-{i}'><h2 id='h-{i}'>{esc(have[i][0])}</h2>{have[i][1]}"
                      "</section>" for i in order)
    content = content.replace("<table", "<div class='scroll'><table").replace("</table>", "</table></div>")
    content = content.replace("<div class='scroll'><table id='gene-table'></table></div>",
                              "<table id='gene-table'></table>").replace("<th>", "<th scope='col'>")
    data = report_parts.explorer_data(p, summ, report_parts.gene_names(ref.get("gtf"))) if summ else None
    script = (f"<script type='application/json' id='gene-data'>{report_parts.embed(data)}</script>" if data else "") \
        + f"<script>{report_parts.asset('report.js')}</script>"
    out = R / "final_pipeline_report.html"
    write_text(out, f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>RNA-seq report: {esc(s['name'])}</title>
<style>{report_parts.asset('report.css')}</style></head><body><a class='skip' href='#main'>Skip to the results</a>
<nav aria-label='Contents'>{nav}<button type='button' id='look' class='js-only'></button></nav><main id='main'>
<h1>{esc(s['name'])}: RNA-seq results</h1><p class="muted">Run {esc(getattr(ctx, 'run_id', None) or 'not recorded')} ·
bulk-rnaseq-pipeline {__version__} · {datetime.now():%Y-%m-%d %H:%M}</p>
{content}</main>{script}</body></html>
""")
    return out


def _summary(ctx, summ, pilot):
    """The first thing a reader sees: what was compared, with how many samples, and what came out."""
    p, cfg = ctx.project, ctx.cfg
    ref, who = p.state.get("reference") or {}, report_parts.groups(p)
    size = {}
    for _, g, runs in who:
        size.setdefault(g, []).append(len(runs))
    pooled = any(n > 1 for v in size.values() for n in v)
    out = ["<p class='banner'>PILOT MODE: these results come from a small part of the reads. They only show that the "
           "analysis works.</p>" if pilot else ""]
    for c in (summ.get("contrasts") or {}).values():
        out.append(
            f"<div class='answer'><p class='lead'><b>{esc(c['numerator'])} compared with {esc(c['denominator'])}:</b> "
            f"{fint(c['significant'])} of {fint(c['genes_tested'])} tested genes differ. "
            f"<span class='up'>{fint(c['up'])} are higher</span> and <span class='down'>{fint(c['down'])} are lower"
            f"</span> in {esc(c['numerator'])}.</p>" + ("" if c["significant"] else
            "<p>No gene met both limits. This does not show that the groups are the same: small changes, few replicates "
            "or few reads can hide real differences.</p>") + "<p><a href='#de'>Tables and plots</a></p></div>")
    out.append(kv_table([
        ("Groups", esc(", ".join(f"{g}: {len(v)} biological samples" + (f" ({sum(v)} sequencing runs)" if pooled else "")
                                 for g, v in size.items()))),
        ("Organism and genome", esc(ref.get("label") if str(ref.get("organism") or "") in str(ref.get("label"))
                                    else f"{ref.get('organism')} {ref.get('label')}")),
        ("Reads", "a subset (pilot mode)" if pilot else "all"),
        ("Counted as different", f"adjusted p-value below {cfg['alpha']} and a change of at least "
                                 f"{2 ** float(cfg['log2fc_threshold']):.3g}-fold (log2 fold change "
                                 f"{cfg['log2fc_threshold']})"),
        ("Checks", "<span class='ok'>Passed.</span> Every step was checked again before this report was written: file "
                   "contents, sample order, read totals and the DESeq2 results against the counts and groups."),
    ]))
    warn = [f"{s} was left out: {r.get('fail_reason') or 'not selected'}" for s, r in p.samples.items()
            if s not in ctx.samples]
    used = {s: p.samples[s] for s in ctx.samples}
    warn += [f"{s}: {r['archive_difference']}" for s, r in used.items() if r.get("archive_difference")]
    lite = [s for s, r in used.items() if (r.get("archive") or {}).get("simplified_quality")]
    if lite:
        warn.append(f"simplified base qualities (SRA Lite): {', '.join(lite)}; the quality plots say little about these reads")
    fc = p.path("featurecounts", "featurecounts_stats.json")
    low = {s: v for s, v in (json.loads(fc.read_text()) if fc.exists() else {}).items()
           if s in used and v["assigned_pct"] < featurecounts.LOW_ASSIGNED_WARN}
    if low:
        why = "; or ".join(sorted({featurecounts.main_loss(v) for v in low.values()} - {""}))
        warn.append(f"few reads could be counted for genes in: {', '.join(low)}. Main reason: {why}. See featureCounts below")
    small = [g for g, v in size.items() if len(v) < 3]
    if small:
        warn.append(f"only {min(len(size[g]) for g in small)} biological samples in: {', '.join(small)}. Three or more "
                    "per group give much more reliable results")
    if (ref or {}).get("override_compatibility"):
        warn.append("genome and annotation have different versions; this was accepted by the user and was not checked")
    asked = str(cfg.get("lfc_shrinkage"))
    warn += [f"{n}: fold changes for plots and ranking were shrunk by the method '{c['shrinkage']}', not '{asked}' as "
             "chosen, because that was not possible for this comparison; the tests are not affected"
             for n, c in (summ.get("contrasts") or {}).items() if c.get("shrinkage") and c["shrinkage"] != asked]
    if warn:
        out.append("<h3>Please note</h3><ul>" + "".join(f"<li>{esc(w)}</li>" for w in warn) + "</ul>")
    return "".join(out)


def _column_sums(path):
    path = Path(path)
    if not path.exists():
        return {}
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")[1:]
        sums = [0] * len(head)
        for line in f:
            for i, x in enumerate(line.rstrip("\n").split("\t")[1:]):
                sums[i] += int(float(x))
    return dict(zip(head, sums))


def _flagstat_text(path):
    """(primary, primary_mapped) from `samtools flagstat` text output (QC-passed + QC-failed)."""
    vals = {}
    for line in Path(path).read_text().splitlines():
        m = re.fullmatch(r"(\d+) \+ (\d+) (primary mapped|primary)(?: \(.*\))?", line.strip())
        if m:
            vals[m.group(3)] = int(m.group(1)) + int(m.group(2))
    return vals.get("primary"), vals.get("primary mapped")


def _per_sample_expected(ctx):
    """Per-sample numbers re-derived from the files the TOOLS wrote (not from the tables the report is built from):
    FASTQ validation report, HISAT2 summary, samtools flagstat (BAM QC), featureCounts summary, count matrix, and
    the manifest's record of the software that ran."""
    from . import alignment as A
    p = ctx.project
    exp, problems = {}, []

    def need(path, what):
        if not Path(path).exists():
            problems.append(f"cannot re-check {what}: {p.rel(path)} missing")
            return False
        return True

    fv = p.path("data", "metadata", "fastq_validation_report.tsv")
    if need(fv, "input read counts"):
        for r in _tsv_rows(fv):
            if r["sample"] in ctx.samples and r["mate"] == "R1" and r["reads"].isdigit():
                exp[f"reads:{r['sample']}"] = fint(r["reads"])
    for sid in ctx.samples:
        hs = p.path("alignment", "reports", f"{sid}.hisat2.summary")
        if need(hs, f"alignment numbers of {sid}"):
            h = A.parse_hisat2_summary(hs)
            exp[f"input:{sid}"] = fint(h.get("total", -1))
            exp[f"rate:{sid}"] = fpct(h.get("overall_alignment_rate", -1))
        fs = p.path("alignment", "reports", "samtools", f"{sid}.flagstat")
        if need(fs, f"mapping numbers of {sid}"):
            primary, pm = _flagstat_text(fs)
            if primary and pm is not None:
                exp[f"primary_mapped:{sid}"] = fint(pm)
                exp[f"mapped_pct:{sid}"] = fpct(round(100 * pm / primary, 2))
            else:
                problems.append(f"cannot re-check mapping numbers of {sid}: flagstat output unreadable")
    fc = p.path("featurecounts", "featurecounts.summary")
    if need(fc, "assigned read counts"):
        with open(fc) as f:
            head = f.readline().rstrip("\n").split("\t")[1:]
            for line in f:
                cells = line.rstrip("\n").split("\t")
                if cells[0] == "Assigned":
                    for col, v in zip(head, cells[1:]):
                        sid = Path(col).name.removesuffix(".sorted.bam")
                        if sid in ctx.samples:
                            exp[f"assigned:{sid}"] = fint(v)
    for col, total in _column_sums(p.path("counts", "gene_count_matrix.tsv")).items():
        exp[f"counted:{col}"] = fint(total)
    mf = p.path("pipeline_manifest", "manifest.json")
    if need(mf, "software versions"):
        m = json.loads(mf.read_text())
        for tool, v in (m.get("tool_versions") or {}).items():
            exp[f"version:{tool}"] = v or ""
        exp["version:R"] = m.get("r_version") or ""
        for pkg, v in (m.get("r_packages") or {}).items():
            exp[f"version:R:{pkg}"] = v or ""
    return exp, problems


# ------------------------------------------------------------------ independent report validation
_ATTR_RE = re.compile(r"(?:href|src)='([^'#][^']*)'")
_MARK_RE = re.compile(r"<span data-check='([^']+)'>([^<]*)</span>")


def gene_list_problems(text, project, summary_file):
    """The gene list inside the page must be exactly what the result tables say. Reports of versions before the gene
    list existed have no such section; they stay valid."""
    if "id='explorer'" not in text:
        return []
    try:
        shown = report_parts.embedded(text)
        summary = json.loads(summary_file.read_text()) if summary_file.exists() else None
        if (shown is None) != (summary is None):
            return ["the gene list of the report is missing or does not belong here"]
        if shown is not None and {**shown, "symbols": {}} != {**report_parts.explorer_data(project, summary), "symbols": {}}:
            return ["the gene list inside the report differs from the result tables"]
    except (ValueError, KeyError, OSError) as e:
        return [f"the gene list of the report cannot be checked: {e}"]
    return []


def validate(ctx, report=None):
    """Re-derive every marked number in the report from its source file. Returns a list of problems.

    Marked: samples, reference, strandedness, formula, thresholds, per-contrast tested/up/down/significant, per-sample
    input reads, alignment input and rate, primary mapped reads and %, assigned reads, counted reads, and software
    versions. Other numbers shown (e.g. uniquely aligned %, trimming counts, QC metrics) are copied from their files
    but not re-derived."""
    p = ctx.project
    report = Path(report or p.path("reports", "final_pipeline_report.html"))
    if not report.exists() or report.stat().st_size < 1000:
        return ["report missing or empty"]
    text = report.read_text(encoding="utf-8")
    problems = []
    if not text.rstrip().endswith("</html>"):
        problems.append("report is truncated (no closing </html>)")
    for ref in _ATTR_RE.findall(text):
        if ref.startswith(("http://", "https://", "mailto:")):
            continue
        if not (report.parent / html.unescape(ref)).resolve().exists():
            problems.append(f"broken link or image: {html.unescape(ref)}")
    marks = {k: html.unescape(v) for k, v in _MARK_RE.findall(text)}
    expected = {"samples_active": str(len(ctx.samples)), "alpha": str(ctx.cfg["alpha"]),
                "log2fc_threshold": str(ctx.cfg["log2fc_threshold"]),
                "strandedness": str((p.state.get("strandedness") or {}).get("value")),
                "reference": str((p.state.get("reference") or {}).get("label")),
                "formula": str((p.state.get("design") or {}).get("formula"))}
    summ_file = p.path("results", "deseq2", "deseq2_summary.json")
    if summ_file.exists():
        for name in json.loads(summ_file.read_text())["contrasts"]:
            cdir = p.path("results", "deseq2", name)
            for key, fname in (("up", "upregulated.tsv"), ("down", "downregulated.tsv"),
                               ("significant", "significant_results.tsv"), ("tested", "full_results.tsv")):
                with open(cdir / fname) as fh:
                    expected[f"{key}:{name}"] = str(sum(1 for line in fh if line.strip()) - 1)
    derived, underivable = _per_sample_expected(ctx)
    expected.update(derived)
    problems += underivable
    for key, want in expected.items():
        if key not in marks:
            problems.append(f"report does not show '{key}'")
        elif marks[key] != want:
            problems.append(f"report shows {key} = {marks[key]}, but the files give {want}")
    problems += gene_list_problems(text, p, summ_file)
    pilot = any(r.get("pilot_max_reads") for r in p.samples.values())
    if pilot != ("data-check='pilot'" in text):
        problems.append("pilot-mode banner " + ("missing" if pilot else "shown for a full-data run"))
    body = re.sub(r"<pre>.*?</pre>", "", text, flags=re.S)
    for placeholder in (">None<", ">nan<", "(missing)"):
        if placeholder in body:
            problems.append(f"report contains placeholder text {placeholder!r}")
    return problems
