"""Python -> R transition: parameter file, Rscript execution, output validation."""
import json
import math
import uuid
from pathlib import Path

from . import PACKAGE_DIR, PipelineError, runner, ui
from .evidence import write_json

R_MAIN = PACKAGE_DIR / "R" / "deseq2_pipeline.R"


def build_params(project, cfg, design, orgdb=None):
    counts = project.path("counts", "gene_count_matrix.tsv")
    meta = project.abs(design["metadata_file"])
    return {
        "counts": str(counts), "metadata": str(meta),
        "formula": design["formula"], "variables": design["variables"],
        "variable_of_interest": design["variable_of_interest"], "reference_level": design["reference_level"],
        "contrasts": design["contrasts"],
        "alpha": float(cfg["alpha"]), "log2fc_threshold": float(cfg["log2fc_threshold"]),
        "lfc_test_threshold": float(cfg["lfc_test_threshold"]),
        "min_count_filter": cfg["min_count_filter"],
        "independent_filtering": bool(cfg["independent_filtering"]), "cooks_cutoff": bool(cfg["cooks_cutoff"]),
        "lfc_shrinkage": cfg["lfc_shrinkage"], "transformation": cfg["transformation"],
        "top_n_genes": int(cfg["top_n_genes"]), "heatmap_max_genes": int(cfg["heatmap_max_genes"]),
        "plot_formats": list(cfg["plot_formats"]), "plot_dpi": int(cfg["plot_dpi"]),
        "annotation": cfg.get("annotation", {}), "orgdb": orgdb,
        "out_dir": str(project.path("results", "deseq2")),
        "plot_dir": str(project.path("results", "plots")),
        "table_dir": str(project.path("results", "tables")),
        "reference": project.state.get("reference", {}).get("label"),
        "strandedness": (project.state.get("strandedness") or {}).get("value"),
    }


def run(rscript, params_path, log_file, validate_only=False, script=R_MAIN):
    cmd = [rscript, "--vanilla", script, params_path] + (["--validate-only"] if validate_only else [])
    res = runner.run(cmd, stage="deseq2", log_file=log_file, capture=True, check=False,
                     description="R: validating design" if validate_only else "R: DESeq2 analysis")
    for line in (res.stdout or "").splitlines():
        if line.startswith("[") and "]" in line:
            tag, _, msg = line[1:].partition("] ")
            if tag in ("OK", "INFO", "WARNING", "ERROR", "SKIPPED"):
                ui.status(tag, "R: " + msg)
    if res.returncode != 0:
        err = [l for l in (res.stdout or "").splitlines() if l.startswith("[ERROR]")]
        meaning = runner.describe_exit(res.returncode)
        what = err[-1][8:] if err else (meaning or f"exit code {res.returncode}")
        if meaning or "no package called" in what or "there is no package" in what:
            remedy = ("the R environment is incomplete or broken: run 'rnaseq-pipeline --check', then main menu 4 "
                      "(Setup and repair) to repair it; the metadata and design are not the problem"
                      if not meaning else
                      "free memory (close other programs, or use a machine with more RAM) and re-run DESeq2; "
                      "partial results are not accepted")
        else:
            remedy = f"see {log_file}; fix the metadata/design and re-run"
        raise PipelineError("R/DESeq2 step failed: " + what, stage="deseq2",
                            cause=runner.tail_file(log_file) if log_file else None, remedy=remedy)
    return res


EXPECTED = ["full_results.tsv", "significant_results.tsv", "upregulated.tsv", "downregulated.tsv",
            "top_upregulated.tsv", "top_downregulated.tsv", "statistics.txt"]


def relocate(params, project):
    """The parameter file records absolute paths; re-point them to where the project is now (moved or copied)."""
    old_root = Path(params["out_dir"]).parents[1]
    new = dict(params)
    for k in ("counts", "metadata", "out_dir", "plot_dir", "table_dir"):
        if params.get(k):
            try:
                new[k] = str(project.root / Path(params[k]).relative_to(old_root))
            except ValueError:
                pass  # outside the project: keep as recorded
    return new


def _repoint(value, old, new):
    """`value` with every path string below `old` moved below `new` (nested lists and dicts included)."""
    if isinstance(value, dict):
        return {k: _repoint(v, old, new) for k, v in value.items()}
    if isinstance(value, list):
        return [_repoint(v, old, new) for v in value]
    if isinstance(value, str) and (value == str(old) or value.startswith(str(old) + "/")):
        return str(new) + value[len(str(old)):]
    return value


def load_summary(project, params=None):
    """deseq2_summary.json with all paths pointing into the project where it is now."""
    folder = project.path("results", "deseq2")
    summary = json.loads((folder / "deseq2_summary.json").read_text(encoding="utf-8"))
    if params is None:
        params = json.loads((folder / "deseq2_params.json").read_text(encoding="utf-8"))
    summary = _repoint(summary, Path(params["out_dir"]).parents[1], project.root)
    for name, c in summary["contrasts"].items():
        c["dir"] = str(folder / name)
    return summary


RESULT_FOLDERS = (("results", "deseq2"), ("results", "plots"), ("results", "tables"))


def run_staged(project, rscript, params, log_file):
    """Run DESeq2 in a private folder and check everything there. Returns the folder; the project's present results
    are untouched until publish()."""
    stage = project.path("temp", f"deseq2-{uuid.uuid4().hex[:12]}")
    staged = {**params, "out_dir": str(stage / "results" / "deseq2"), "plot_dir": str(stage / "results" / "plots"),
              "table_dir": str(stage / "results" / "tables")}
    for k in ("out_dir", "plot_dir", "table_dir"):
        Path(staged[k]).mkdir(parents=True)
    pfile = stage / "deseq2_params.json"
    write_json(pfile, staged)
    run(rscript, pfile, log_file)
    sfile = Path(staged["out_dir"]) / "deseq2_summary.json"
    if not sfile.exists():
        raise PipelineError("DESeq2 summary missing — the R step did not complete", stage="deseq2")
    check_results(staged, json.loads(sfile.read_text(encoding="utf-8")))
    summary = json.loads(sfile.read_text(encoding="utf-8"))
    write_json(sfile, _repoint(summary, stage, project.root))
    write_json(Path(staged["out_dir"]) / "deseq2_params.json", params)
    return stage


def validate_outputs(project, params):
    """Check R outputs structurally and for internal consistency. Returns summary dict."""
    params = relocate(params, project)
    if not (Path(params["out_dir"]) / "deseq2_summary.json").exists():
        raise PipelineError("DESeq2 summary missing — the R step did not complete", stage="deseq2")
    try:
        recorded = json.loads(project.path("results", "deseq2", "deseq2_params.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        recorded = params
    return check_results(params, load_summary(project, recorded))


def check_results(params, summary):
    out_dir = Path(params["out_dir"])
    problems = []
    for f in ("normalized_counts.tsv", "size_factors.tsv", "dds.rds", "R_sessionInfo.txt"):
        if not (out_dir / f).exists():
            problems.append(f"missing {f}")
    if [name for name in summary["contrasts"]] != [f"{params['variable_of_interest']}_{a}_vs_{b}"
                                                   for a, b in params["contrasts"]]:
        problems.append("contrast results differ from the requested contrasts")
    for name, c in summary["contrasts"].items():
        problems += [f"{name}: missing {f}" for f in EXPECTED if not (Path(c["dir"]) / f).exists()]
        problems += [f"{name}: plot missing {f}" for f in _files(c.get("plots"))
                     if not Path(f).exists() or Path(f).stat().st_size == 0]
    problems += [f"QC plot missing: {f}" for f in _files(summary.get("qc_plots")) if not Path(f).exists()]
    if not problems:
        try:
            problems += _table_checks(params, summary)
            problems += independent_checks(params, summary)     # also after a finding above: it names the cause
            if not problems:
                problems += plot_data_checks(params, summary)
        except (ValueError, KeyError, IndexError) as e:          # a damaged table is a finding, not a crash
            problems.append(f"a result table cannot be read: {e}")
    if problems:
        raise PipelineError("DESeq2 output validation failed:\n  - " + "\n  - ".join(problems), stage="deseq2",
                            cause="the R results are inconsistent with the count matrix and design they were "
                                  "computed from (R/DESeq2 malfunction, or result files edited afterwards)",
                            remedy="re-run the DESeq2 stage; if it repeats, report it with logs/deseq2/")
    return summary


def _files(plots):
    return [f for files in (plots or {}).values() for f in (files if isinstance(files, list) else [files])]


NUMERIC = ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")


def _table_checks(params, summary):
    """The result tables of every contrast agree with each other, with the thresholds and with the summary."""
    problems = []
    if len(_rows(Path(params["out_dir"]) / "normalized_counts.tsv")) != summary["genes_tested"]:
        problems.append(f"normalized counts do not have the {summary['genes_tested']} genes tested")
    for name, c in summary["contrasts"].items():
        cdir = Path(c["dir"])
        full, up, down, sig, top_up, top_down = (_rows(cdir / f"{t}.tsv") for t in (
            "full_results", "upregulated", "downregulated", "significant_results", "top_upregulated",
            "top_downregulated"))
        found = []
        if not full or not {"gene_id", "regulation", *NUMERIC} <= set(full[0]):
            problems.append(f"{name}: results lack columns "
                            f"{sorted({'gene_id', 'regulation', *NUMERIC} - set(full[0] if full else ()))}")
            continue
        for r in full:
            for k in NUMERIC:
                _number(r[k], f"{name}: {k} of {r['gene_id']}")
            if _num(r["baseMean"]) is None or (_num(r["pvalue"]) is None and _num(r["padj"]) is not None):
                found.append(f"{r['gene_id']}: baseMean missing, or padj without a p-value")
        if len(full) != c["genes_tested"]:
            found.append(f"full_results has {len(full)} rows, expected {c['genes_tested']}")
        if (len(up), len(down), len(sig)) != (c["up"], c["down"], c["significant"]) or c.get("padj_not_na") != sum(
                _num(r["padj"]) is not None for r in full):
            found.append("up/down/significant/tested gene numbers differ from the summary")
        found += check_threshold_sets(full, up, down, sig, params["alpha"], params["log2fc_threshold"])
        if not found:
            def rank(r):
                return (0, _num(r["padj"]), -abs(_num(r["log2FoldChange"]) or 0)) if _num(r["padj"]) is not None \
                    else (1, -abs(_num(r["log2FoldChange"]) or 0), 0)
            if any(rank(a)[0] > rank(b)[0] or (rank(a)[:2] > rank(b)[:2] and rank(a)[0] == 0)
                   for a, b in zip(full, full[1:])):
                found.append("full_results is not ordered by adjusted p-value")
            n = params["top_n_genes"]
            for label, table, expected in (
                    ("significant", sig, [r for r in full if r["regulation"] != "ns"]),
                    ("upregulated", up, [r for r in full if r["regulation"] == "up"]),
                    ("downregulated", down, [r for r in full if r["regulation"] == "down"]),
                    ("top upregulated", top_up, up[:n]), ("top downregulated", top_down, down[:n])):
                if table != expected:
                    found.append(f"{label} table does not list the expected genes in the order of full_results")
        problems += [f"{name}: {x}" for x in found]
    return problems


# ---------------------------------------------------------------- independent re-derivation (no trust in R)
SIZE_FACTOR_RTOL = 1e-6
DIRECTION_MIN_AGREEMENT = 0.9   # a correct contrast agrees on ~100% of strong genes; a swapped one on ~0%
DIRECTION_MIN_GENES = 5


def _matrix(path):
    with open(path) as f:
        samples = f.readline().rstrip("\n").split("\t")[1:]
        rows = {}
        for line in f:
            if line.strip():
                parts = line.rstrip("\n").split("\t")
                values = [float(x) for x in parts[1:]]
                if parts[0] in rows or len(values) != len(samples) or not all(map(math.isfinite, values)):
                    raise ValueError(f"{Path(path).name}: repeated, incomplete or invalid row {parts[0]}")
                rows[parts[0]] = values
    return samples, rows


def _median(v):
    v = sorted(v)
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2


MIN_REPLICATES_FOR_REPLACEMENT = 7   # DESeq(minReplicatesForReplace = 7), the DESeq2 default


def _fitted_counts(params, summary, counts, samples, meta, sf):
    """{gene: {sample: count used in the final fit}} for the outliers DESeq2 replaced; ValueError if the record is not
    exactly what DESeq2's rule allows: only samples in a group of 7 or more (same value of every design variable),
    Cook's distance above the cutoff, and the new count = 20% trimmed mean of the normalized counts x size factor,
    truncated to a whole number."""
    if "replacement_count" not in summary:
        return None
    rows = _rows(Path(params["out_dir"]) / "replacements.tsv")
    if len(rows) != summary["replacement_count"]:
        raise ValueError(f"{len(rows)} replacement(s) recorded, the summary says {summary['replacement_count']}")
    column = {s: i for i, s in enumerate(samples)}
    out = {}
    for row in rows:
        g, s = row["gene_id"], row["sample"]
        if g not in counts or s not in column or s in out.get(g, {}):
            raise ValueError(f"unknown or repeated replacement {g}/{s}")
        group = [x for x in samples if all(meta[x][v] == meta[s][v] for v in params["variables"])]
        if len(group) < MIN_REPLICATES_FOR_REPLACEMENT:
            raise ValueError(f"{g}/{s} was replaced although its group has only {len(group)} replicates")
        if "cooks" in row and not _number(row["cooks"], f"{g}/{s}") > _number(row["cooks_cutoff"], f"{g}/{s}"):
            raise ValueError(f"{g}/{s} was replaced although its Cook's distance is not above the cutoff")
        original, fitted = int(row["original"]), int(row["fitted"])
        normalized = sorted(v / sf[x] for v, x in zip(counts[g], samples))
        trim = len(samples) // 5
        middle = normalized[trim:len(normalized) - trim]
        exact = math.fsum(middle) / len(middle) * sf[s]
        if original != counts[g][column[s]] or fitted == original or fitted not in (
                int(exact * (1 - 1e-12)), int(exact * (1 + 1e-12))):
            raise ValueError(f"{g}/{s}: replacement {original} -> {fitted} disagrees with the count matrix "
                             f"({counts[g][column[s]]:g}) or the trimmed mean ({exact:.6g})")
        out.setdefault(g, {})[s] = fitted
    return out


def _fitted_means(params, summary, counts, samples, meta, sf):
    """{gene: mean of the normalized fitted counts} for genes with replaced outliers."""
    return {g: math.fsum(new.get(s, v) / sf[s] for v, s in zip(counts[g], samples)) / len(samples)
            for g, new in (_fitted_counts(params, summary, counts, samples, meta, sf) or {}).items()}


def _adjusted_difference(design_rows, values):
    """Coefficient of the last column of an additive design (least squares), or None if it cannot be separated."""
    n = len(design_rows[0])
    m = [[math.fsum(r[i] * r[j] for r in design_rows) for j in range(n)]
         + [math.fsum(r[i] * v for r, v in zip(design_rows, values))] for i in range(n)]
    for i in range(n):
        k = max(range(i, n), key=lambda x: abs(m[x][i]))
        if abs(m[k][i]) < 1e-9:
            return None
        m[i], m[k] = m[k], m[i]
        for x in range(n):
            if x != i:
                f = m[x][i] / m[i][i]
                m[x] = [a - f * b for a, b in zip(m[x], m[i])]
    return m[-1][n] / m[-1][n - 1]


def _direction(params, samples, meta, groups, num, den):
    """Function gene values -> sign-giving difference num - den. With further design variables (batch, sex, ...) the
    comparison is adjusted for them: unadjusted group means can point the other way in an unbalanced design."""
    voi = params["variable_of_interest"]
    others = [v for v in params["variables"] if v != voi]
    a, b = ([samples.index(s) for s in groups[x]] for x in (num, den))
    if not others:
        return lambda v: math.fsum(v[i] for i in a) / len(a) - math.fsum(v[i] for i in b) / len(b)
    use = list(range(len(samples)))
    rows = [[1.0] for _ in use]
    for v in others:
        for level in sorted({meta[samples[i]][v] for i in use})[1:]:
            for r, i in zip(rows, use):
                r.append(float(meta[samples[i]][v] == level))
    for level in [x for x in groups if x not in (num, den)] + [num]:
        for r, i in zip(rows, use):
            r.append(float(meta[samples[i]][voi] == level))
    return lambda v: _adjusted_difference(rows, [math.log2(v[i] + 0.5) for i in use])


def _pvalue_problems(full):
    """p = two-sided normal tail of the Wald statistic; padj = Benjamini-Hochberg over exactly the genes that keep a
    padj (independent filtering drops genes by low mean, Cook's filtering removes the p-value itself)."""
    wrong_p, tested, filtered = [], [], []
    for r in full:
        p, q, z = _num(r["pvalue"]), _num(r["padj"]), _num(r["stat"])
        if p is None:
            continue
        if z is not None:
            expected = min(1.0, math.erfc(abs(z) / math.sqrt(2)))
            if abs(p - expected) > 1e-6 * expected + 1e-300:
                wrong_p.append(r["gene_id"])
        (filtered if q is None else tested).append((p, q, _num(r["baseMean"]), r["gene_id"]))
    out = [f"pvalue does not belong to the test statistic for {len(wrong_p)} gene(s) (e.g. {wrong_p[:3]})"] if wrong_p else []
    tested.sort()
    best, wrong_q = 1.0, []
    for i in range(len(tested) - 1, -1, -1):
        best = min(best, tested[i][0] * len(tested) / (i + 1))
        if abs(tested[i][1] - best) > 1e-6 * best + 1e-300:
            wrong_q.append(tested[i][3])
    if wrong_q:
        out.append(f"padj is not the Benjamini-Hochberg adjustment of the p-values for {len(wrong_q)} gene(s) "
                   f"(e.g. {wrong_q[:3]})")
    if tested and filtered and max(x[2] for x in filtered) > min(x[2] for x in tested) * (1 + 1e-9):
        out.append("padj is missing for genes that independent filtering (by low mean count) would keep")
    return out


def independent_checks(params, summary):
    """Recompute from the count matrix and the metadata what DESeq2 must have produced, and compare:

    * the genes tested = the genes passing the documented low-count filter (none dropped, none added),
    * size factors = median-of-ratios on those genes; normalized counts = counts / size factor,
    * recorded outlier replacements follow DESeq2's rule (see _fitted_counts),
    * baseMean = mean of the normalized counts (of the fitted counts for genes with a replaced outlier),
    * p-values belong to the test statistics, padj is their Benjamini-Hochberg adjustment,
    * the direction of every contrast: log2FC of strong genes has the sign of the difference between the groups in
      the normalized counts, adjusted for the other design variables (a swapped baseline flips it).
    """
    problems = []
    out_dir = Path(params["out_dir"])
    samples, counts = _matrix(params["counts"])
    meta = {r["sample"]: r for r in _rows(params["metadata"])}
    voi = params["variable_of_interest"]
    groups = {}
    for s in samples:
        groups.setdefault(meta[s][voi], []).append(s)
    mcf = params["min_count_filter"]
    min_samples = (min(len(v) for v in groups.values()) if mcf["min_samples"] == "smallest_group"
                   else int(mcf["min_samples"]))
    kept = {g for g, v in counts.items() if sum(x >= mcf["min_count"] for x in v) >= min_samples}

    nsamples, norm = _matrix(out_dir / "normalized_counts.tsv")
    if nsamples != samples:
        return [f"normalized counts samples {nsamples} differ from the count matrix {samples}"]
    for label, genes in [("normalized counts", set(norm))] + [
            (f"{n}: full_results", {r["gene_id"] for r in _rows(Path(c["dir"]) / "full_results.tsv")})
            for n, c in summary["contrasts"].items()]:
        if genes != kept:
            problems.append(f"{label} does not match the low-count filter (>= {mcf['min_count']} reads in >= "
                            f"{min_samples} samples): {len(kept - genes)} gene(s) missing, "
                            f"{len(genes - kept)} unexpected (e.g. {sorted((kept - genes) | (genes - kept))[:3]})")
    if problems:
        return problems

    # size factors: median of ratios over genes without zeros (DESeq2's default estimator)
    logs = {g: [math.log(x) for x in counts[g]] for g in kept if all(x > 0 for x in counts[g])}
    sf = {r["sample"]: float(r["size_factor"]) for r in _rows(out_dir / "size_factors.tsv")}
    if not logs:
        problems.append("no gene without zero counts: size factors cannot be verified")
    else:
        for j, s in enumerate(samples):
            expected = math.exp(_median([v[j] - sum(v) / len(v) for v in logs.values()]))
            if s not in sf or abs(sf[s] - expected) > SIZE_FACTOR_RTOL * expected:
                problems.append(f"size factor of {s} is {sf.get(s)}, median-of-ratios gives {expected:.6g}")
    if problems:
        return problems
    try:
        fitted = _fitted_counts(params, summary, counts, samples, meta, sf)
        means = _fitted_means(params, summary, counts, samples, meta, sf)
    except (OSError, ValueError, KeyError, IndexError) as e:
        return [f"invalid record of replaced outlier counts: {e}"]
    worst = max(abs(norm[g][j] - counts[g][j] / sf[s]) for g in kept for j, s in enumerate(samples))
    if worst > 1e-3:
        problems.append(f"normalized counts differ from counts / size factor (max difference {worst:.3g})")

    for name, c in summary["contrasts"].items():
        full = _rows(Path(c["dir"]) / "full_results.tsv")
        ids = [r["gene_id"] for r in full]
        if len(ids) != len(set(ids)):
            problems.append(f"{name}: gene IDs repeated in full_results")
        bad_bm, bad_p = [], []
        for r in full:
            g, bm = r["gene_id"], _num(r.get("baseMean"))
            mean = means[g] if g in means else sum(norm[g]) / len(norm[g])
            if bm is None or abs(bm - mean) > 1e-3 + 1e-6 * mean:
                bad_bm.append(g)
            pv, pa = _num(r.get("pvalue")), _num(r.get("padj"))
            if any(x is not None and not 0 <= x <= 1 for x in (pv, pa)) or (
                    pv is not None and pa is not None and pa < pv * (1 - 1e-9)):
                bad_p.append(g)
        if bad_bm:
            problems.append(f"{name}: baseMean is not the mean of the normalized counts for {len(bad_bm)} "
                            f"gene(s) (e.g. {bad_bm[:3]})"
                            + ("" if fitted is not None or not any(
                                sum(all(meta[x][v] == meta[s][v] for v in params["variables"]) for x in samples)
                                >= MIN_REPLICATES_FOR_REPLACEMENT for s in samples) else
                               " — results of an older version, which did not record replaced outlier counts; "
                               "re-run DESeq2"))
        if bad_p:
            problems.append(f"{name}: pvalue/padj outside [0, 1] or padj < pvalue for {len(bad_p)} gene(s) "
                            f"(e.g. {bad_p[:3]})")
        problems += [f"{name}: {x}" for x in _pvalue_problems(full)]
        num, den = _contrast_levels(params, name)
        if num is None:
            problems.append(f"{name}: not one of the requested contrasts")
            continue
        difference = _direction(params, samples, meta, groups, num, den)
        agree = total = 0
        for r in full:
            lfc, pa = _num(r.get("log2FoldChange")), _num(r.get("padj"))
            if lfc is None or pa is None or pa >= params["alpha"] or abs(lfc) < 1:
                continue
            g = r["gene_id"]
            new = (fitted or {}).get(g, {})
            d = difference([new[s] / sf[s] if s in new else v for v, s in zip(norm[g], samples)])
            if d is None:
                continue
            total += 1
            agree += (d > 0) == (lfc > 0)
        if total >= DIRECTION_MIN_GENES and agree / total < DIRECTION_MIN_AGREEMENT:
            problems.append(f"{name}: direction check failed — only {agree} of {total} significant genes have a "
                            f"log2FC sign matching {num} vs {den} in the normalized counts "
                            "(numerator and baseline appear swapped)")
        c["direction_check"] = {"genes": total, "agreeing": agree}
    return problems


def _close(a, b, rel=1e-9):
    a, b = _num(a), _num(b)
    if a is None or b is None:
        return a is None and b is None
    return abs(a - b) <= rel * max(1.0, abs(a), abs(b))


def _zscored_rows(path, samples, genes, label):
    """A heatmap's data: exactly `genes` in order, one column per sample, every row z-scored (mean 0, sd 1, or a
    constant row set to 0). Values are rounded to 4 decimals by R, hence the tolerance."""
    rows = _rows(path)
    head = list(rows[0]) if rows else []
    problems = []
    if [r["gene_id"] for r in rows] != genes:
        problems.append(f"{label}: shows {len(rows)} gene(s) but should show the {len(genes)} gene(s) "
                        f"{genes[:3]}{'…' if len(genes) > 3 else ''} in this order")
    if head and head[1:] != samples:
        problems.append(f"{label}: columns {head[1:]} are not the samples {samples}")
    for r in rows:
        v = [_num(r.get(s)) for s in samples]
        if any(x is None for x in v):
            problems.append(f"{label}: non-numeric value for {r['gene_id']}")
            break
        mean = sum(v) / len(v)
        sd = (sum((x - mean) ** 2 for x in v) / (len(v) - 1)) ** 0.5 if len(v) > 1 else 0.0
        if abs(mean) > 1e-3 or not (abs(sd - 1) < 1e-3 or all(x == 0 for x in v)):
            problems.append(f"{label}: row {r['gene_id']} is not z-scored (mean {mean:.4f}, sd {sd:.4f})")
            break
    return problems


def _square_matrix(path, samples, label, diagonal, symmetric_tol, lo=None, hi=None):
    rows = _rows(path)
    if [r["sample"] for r in rows] != samples or (rows and [k for k in rows[0] if k != "sample"] != samples):
        return [f"{label}: rows/columns are not the samples {samples}"]
    for i, r in enumerate(rows):
        for j, s in enumerate(samples):
            v, w = _num(r[s]), _num(rows[j][samples[i]])
            if v is None or w is None or abs(v - w) > symmetric_tol:
                return [f"{label}: matrix is not symmetric ({samples[i]} vs {s}: {r[s]} / {rows[j][samples[i]]})"]
            if i == j and abs(v - diagonal) > symmetric_tol:
                return [f"{label}: diagonal value for {s} is {v}, expected {diagonal}"]
            if (lo is not None and v < lo - symmetric_tol) or (hi is not None and v > hi + symmetric_tol):
                return [f"{label}: value {v} for {samples[i]}/{s} outside [{lo}, {hi}]"]
    return []


def plot_data_checks(params, summary):
    """Every plot is drawn from a data table saved next to it. Reconcile those tables with the result files, so a
    plot cannot show different genes, values or up/down labels than the tables report:

    * MA / volcano data = full_results (same genes, baseMean, fold changes, padj, regulation labels),
    * heatmaps = exactly the significant genes (capped) / the top-N genes by padj, each row z-scored,
    * library sizes = count-matrix column sums; PCA/distance/correlation tables cover the samples and are
      well-formed (the VST values themselves come from DESeq2 and are not recomputed here).
    """
    problems = []
    tdir = Path(params["table_dir"])
    samples, counts = _matrix(params["counts"])
    meta = {r["sample"]: r for r in _rows(params["metadata"])}
    voi = params["variable_of_interest"]
    for name, c in summary["contrasts"].items():
        cdir = Path(c["dir"])
        full = _rows(cdir / "full_results.tsv")
        by_id = {r["gene_id"]: r for r in full}
        lfc_col = "log2FoldChange_shrunk" if full and "log2FoldChange_shrunk" in full[0] else "log2FoldChange"
        pdir = cdir / "plot_data"
        ma = _rows(pdir / "ma_plot_data.tsv") if (pdir / "ma_plot_data.tsv").exists() else None
        if ma is None:
            problems.append(f"{name}: MA plot data missing")
        elif [r["gene_id"] for r in ma] != [r["gene_id"] for r in full]:
            problems.append(f"{name}: MA plot data has {len(ma)} gene(s), full_results has {len(full)}")
        else:
            bad = [r["gene_id"] for r in ma if not (_close(r["baseMean"], by_id[r["gene_id"]]["baseMean"])
                   and _close(r["log2FC"], by_id[r["gene_id"]][lfc_col])
                   and r["regulation"] == by_id[r["gene_id"]]["regulation"])]
            if bad:
                problems.append(f"{name}: MA plot data differs from full_results for {len(bad)} gene(s) (e.g. {bad[:3]})")
        expected = [r for r in full if _num(r.get("padj")) is not None]
        vd = _rows(pdir / "volcano_data.tsv") if (pdir / "volcano_data.tsv").exists() else None
        if vd is None:
            problems.append(f"{name}: volcano plot data missing")
        elif [r["gene_id"] for r in vd] != [r["gene_id"] for r in expected]:
            problems.append(f"{name}: volcano plot data has {len(vd)} gene(s), expected the {len(expected)} with padj")
        else:
            bad = [r["gene_id"] for r in vd if not (_close(r["log2FoldChange"], by_id[r["gene_id"]]["log2FoldChange"])
                   and _close(r["padj"], by_id[r["gene_id"]]["padj"])
                   and r["regulation"] == by_id[r["gene_id"]]["regulation"])]
            if bad:
                problems.append(f"{name}: volcano plot data differs from full_results for {len(bad)} gene(s) "
                                f"(e.g. {bad[:3]}) — the plot would highlight different genes than the tables")
        sig = [r["gene_id"] for r in full if r["regulation"] != "ns"]
        hm = pdir / "significant_heatmap_zscores.tsv"
        if len(sig) >= 2:
            if not hm.exists():
                problems.append(f"{name}: significant-gene heatmap data missing")
            else:
                problems += [f"{name}: {x}" for x in
                             _zscored_rows(hm, samples, sig[:params["heatmap_max_genes"]], "significant-gene heatmap")]
        elif hm.exists():
            problems.append(f"{name}: significant-gene heatmap data exists but fewer than 2 genes are significant")
        top = [r["gene_id"] for r in expected][:params["top_n_genes"]]
        th = pdir / "top_genes_heatmap_zscores.tsv"
        if len(top) >= 2:
            if not th.exists():
                problems.append(f"{name}: top-gene heatmap data missing")
            else:
                problems += [f"{name}: {x}" for x in _zscored_rows(th, samples, top, "top-gene heatmap")]
    # QC plots
    lib = _rows(tdir / "library_sizes.tsv") if (tdir / "library_sizes.tsv").exists() else None
    if lib is None:
        problems.append("library size plot data missing")
    else:
        colsum = {s: sum(v[j] for v in counts.values()) for j, s in enumerate(samples)}
        if [r["sample"] for r in lib] != samples:
            problems.append(f"library size plot data samples {[r['sample'] for r in lib]} != {samples}")
        else:
            bad = [r["sample"] for r in lib if _num(r["library_size"]) != colsum[r["sample"]]
                   or r.get("group") != meta[r["sample"]][voi]]
            if bad:
                problems.append(f"library size plot data differs from the count-matrix column sums / groups for {bad}")
    pca = _rows(tdir / "pca_coordinates.tsv") if (tdir / "pca_coordinates.tsv").exists() else None
    if pca is None:
        problems.append("PCA plot data missing")
    elif [r["sample"] for r in pca] != samples or any(
            r.get(v) != meta[r["sample"]][v] for r in pca for v in params["variables"]):
        problems.append("PCA plot data: samples or their groups differ from the metadata")
    var = _rows(tdir / "pca_variance.tsv") if (tdir / "pca_variance.tsv").exists() else []
    total = sum(_num(r["variance_percent"]) or 0 for r in var)
    if var and abs(total - 100) > 0.05 * len(var) + 0.1:
        problems.append(f"PCA variance percentages sum to {total:.1f}, not 100")
    for f, label, diag, tol, lo, hi in (("sample_distances.tsv", "sample distance matrix", 0.0, 1e-6, 0.0, None),
                                        ("sample_correlation.tsv", "sample correlation matrix", 1.0, 1e-4, -1.0, 1.0)):
        if not (tdir / f).exists():
            problems.append(f"{label} data missing")
        else:
            problems += _square_matrix(tdir / f, samples, label, diag, tol, lo, hi)
    return problems


def _contrast_levels(params, name):
    voi = params["variable_of_interest"]
    for num, den in params["contrasts"]:
        if name == f"{voi}_{num}_vs_{den}":
            return num, den
    return None, None


def _num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None  # "NA" (e.g. padj removed by independent filtering)
    return x if math.isfinite(x) else None


def _number(v, what):
    """A finite number, or None for NA. Anything else in a result column is damage, not a missing value."""
    if v == "NA":
        return None
    x = _num(v)
    if x is None:
        raise ValueError(f"{what} is {v!r}, neither a number nor NA")
    return x


def check_threshold_sets(full, up, down, sig, alpha, t):
    """Independently re-derive the up/down/significant gene sets from the full table and the configured
    thresholds, and require the written tables to match them EXACTLY (nothing missing, nothing extra)."""
    exp_up, exp_down = set(), set()
    for r in full:
        padj, lfc = _num(r.get("padj")), _num(r.get("log2FoldChange"))
        if padj is None or lfc is None or not padj < alpha:
            continue
        if lfc >= t:
            exp_up.add(r["gene_id"])
        elif lfc <= -t:
            exp_down.add(r["gene_id"])
    problems = []
    original = {r["gene_id"]: r for r in full}
    for label, expected, table in (("upregulated", exp_up, up), ("downregulated", exp_down, down),
                                   ("significant", exp_up | exp_down, sig)):
        got = [r["gene_id"] for r in table]
        if len(got) != len(set(got)):
            problems.append(f"{label} table lists a gene more than once")
        mismatch = sum(r != original[r["gene_id"]] for r in table if r["gene_id"] in original)
        if mismatch:
            problems.append(f"{label} table differs from full_results in {mismatch} row(s)")
        missing, extra = expected - set(got), set(got) - expected
        if missing:
            problems.append(f"{len(missing)} gene(s) meet the {label} criteria but are missing from the table "
                            f"(e.g. {sorted(missing)[:3]})")
        if extra:
            problems.append(f"{len(extra)} gene(s) in the {label} table do not meet padj < {alpha} and "
                            f"|log2FC| >= {t} (e.g. {sorted(extra)[:3]})")
    labels = {r["gene_id"]: r.get("regulation") for r in full}
    wrong = [g for g in exp_up if labels.get(g) != "up"] + [g for g in exp_down if labels.get(g) != "down"]
    wrong += [g for g in labels.keys() - (exp_up | exp_down) if labels[g] != "ns"]
    if wrong:
        problems.append(f"'regulation' column disagrees with the thresholds for {len(wrong)} gene(s)")
    return problems


def _rows(path):
    """Rows of a TSV as dicts. ValueError for a repeated column, or a row that is cut short or too long."""
    name = Path(path).name
    with open(path, encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        if len(set(head)) != len(head):
            raise ValueError(f"{name}: repeated column names")
        rows = []
        for n, line in enumerate(f, 2):
            if not line.strip():
                continue
            cells = line.rstrip("\n").split("\t")
            if len(cells) != len(head) or not line.endswith("\n"):
                raise ValueError(f"{name}: line {n} is incomplete ({len(cells)} of {len(head)} columns)")
            rows.append(dict(zip(head, cells)))
    return rows
