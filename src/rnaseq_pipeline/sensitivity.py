"""Optional: does a result depend on one single biological sample? (`--project DIR --sensitivity`)

The verified primary test is repeated without each biological sample in turn. The primary results are never changed,
and the outcome is no advice to leave a sample out: it only shows which statements rest on which samples."""
import csv
import json
import os
import shutil
import uuid
from datetime import datetime

from . import PACKAGE_DIR, PipelineError, __version__, design, r_bridge, ui, workflow
from .evidence import digest, write_json, write_text

R_SCRIPT = PACKAGE_DIR / "R" / "sensitivity.R"
RULES = {"declared": "the low-count filter of the project is applied to the remaining samples",
         "fixed": "the low-count filter asks for the same number of samples as in the primary analysis"}
COLUMNS = ["gene_id", "primary_log2fc", "primary_padj", "primary_call", "same_direction", "same_call", "log2fc_min",
           "log2fc_max", "padj_max", "refits", "not_tested_low_counts", "without_p_value", "without_adjusted_p_value",
           "influential_omissions"]


def read_table(path):
    with open(path, encoding="utf-8", newline="") as f:
        head = f.readline().rstrip("\n").split("\t")
        r = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        return head, {x[0]: x for x in r if x}


def omissions(table, variables):
    """[(samples left out, why)]: every sample once. When the rest of its block (pair, batch) would hold only one of the
    compared groups, that rest says nothing about the difference any more, so the whole block is left out together."""
    interest, rows, out, seen = variables[-1], table["rows"], [], set()
    for s in rows:
        gone, why = {s}, "single sample"
        for v in variables[:-1]:
            block = [x for x in rows if rows[x][v] == rows[s][v]]
            before = {rows[x][interest] for x in block}
            rest = {rows[x][interest] for x in block if x != s}
            if len(before) > 1 and len(rest) == 1:
                gone |= set(block)
                why = f"all samples of {v} {rows[s][v]}, which would no longer hold two groups"
        if frozenset(gone) not in seen:
            seen.add(frozenset(gone))
            out.append(([x for x in rows if x in gone], why))
    return out


def plan(table, d, rule, params, primary_min_samples):
    """-> (refits, skipped). Each refit satisfies the same design rules as a primary analysis."""
    variables, refits, skipped = d["variables"], [], []
    declared = params["min_count_filter"]["min_samples"]
    for i, (gone, why) in enumerate(omissions(table, variables), 1):
        rest = {"columns": table["columns"], "rows": {s: r for s, r in table["rows"].items() if s not in gone}}
        problems = design.validate(rest, d["formula"], d["reference_level"], d["contrasts"])
        if problems:
            skipped.append({"left_out": gone, "what": why, "reason": "; ".join(problems)})
            continue
        levels = [r[variables[-1]] for r in rest["rows"].values()]
        need = primary_min_samples if rule == "fixed" else min(levels.count(x) for x in set(levels)) \
            if declared == "smallest_group" else int(declared)
        refits.append({"id": f"r{i:03d}", "left_out": gone, "what": why, "samples": list(rest["rows"]),
                       "min_samples": need})
    return refits, skipped


def number(x):
    return None if x in ("NA", "NaN", "", None) else float(x)


def call(lfc, padj, alpha, limit):
    if padj is None or lfc is None:
        return "ns"
    return "ns" if not (padj < alpha and abs(lfc) >= limit) else "up" if lfc > 0 else "down"


def compare(primary, refits, alpha, limit):
    """primary: {gene: (log2fc, padj)}; refits: [(name, {gene: (log2fc, pvalue, padj)})]. One row for each gene.
    A count is only given with the number of refits it is based on; without any, it is 'unavailable'."""
    out = []
    for gene, (lfc, padj) in primary.items():
        base = call(lfc, padj, alpha, limit)
        tested, judged, same_dir, same_call, effects, ps = 0, 0, 0, 0, [], []
        low = no_p = no_padj = 0
        influential = []
        for name, table in refits:
            if gene not in table:
                low += 1
                continue
            x, p, q = table[gene]
            changed = False
            if x is not None and lfc is not None:
                tested += 1
                effects.append(x)
                agrees = (x > 0) == (lfc > 0) and (x < 0) == (lfc < 0)
                same_dir += agrees
                changed = not agrees and base != "ns"
            if p is None:
                no_p += 1
            elif q is None:
                no_padj += 1
            else:
                judged += 1
                ps.append(q)
                agrees = call(x, q, alpha, limit) == base
                same_call += agrees
                changed = changed or not agrees
            if changed:
                influential.append(name)
        out.append([gene, lfc, padj, base, f"{same_dir}/{tested}" if tested else "unavailable",
                    f"{same_call}/{judged}" if judged else "unavailable", min(effects, default=None),
                    max(effects, default=None), max(ps, default=None), len(refits), low, no_p, no_padj,
                    ";".join(influential)])
    return out


def _inputs(p):
    base = p.path("results", "deseq2")
    files = [p.path("counts", "gene_count_matrix.tsv"), p.path("counts", "sample_metadata.tsv"),
             base / "deseq2_params.json", *sorted(base.glob("*/full_results.tsv"))]
    return {p.rel(f): digest(f) for f in files}


def is_current(p, rule):
    """True if a finished sensitivity analysis belongs to the present primary results."""
    try:
        return json.loads(p.path("sensitivity", rule, "summary.json").read_text())["inputs"] == _inputs(p)
    except (OSError, ValueError, KeyError):
        return False


def run(ctx, rule="declared"):
    p = ctx.project
    state, why = workflow.stage_status(ctx, workflow.BY_KEY["deseq2_completed"], deep=True)
    if state != "VALID":
        raise PipelineError("the primary DESeq2 results are not complete and verified" + (f": {why}" if why else ""),
                            remedy="finish the project first; the sensitivity analysis only repeats a valid test")
    d = design.confirmed_design(p)
    params = r_bridge.relocate(json.loads(p.path("results", "deseq2", "deseq2_params.json").read_text()), p)
    primary = r_bridge.load_summary(p)
    table = design.new_table(d["samples"])
    design.import_tsv(table, p.abs(d["metadata_file"]))
    refits, skipped = plan(table, d, rule, params, primary["min_samples_filter"])
    ui.section("WITHOUT EACH BIOLOGICAL SAMPLE IN TURN")
    ui.kv([("Primary results", "verified; they are not changed"), ("Filter", RULES[rule]),
           ("Repeats", f"{len(refits)} possible, {len(skipped)} not possible")])
    for x in skipped:
        ui.skipped(f"without {', '.join(x['left_out'])}: {x['reason']}")
    if not refits:
        raise PipelineError("this design does not allow any sample to be left out",
                            cause="after leaving one out, no valid comparison with at least 2 biological samples in "
                                  "each group remains", remedy="more biological replicates are needed; this says "
                                                               "nothing about the primary results")
    inputs, stage = _inputs(p), p.path("temp", f"sensitivity-{uuid.uuid4().hex[:12]}")
    (stage / "refits").mkdir(parents=True)
    everything = {"id": "all", "samples": d["samples"], "min_samples": primary["min_samples_filter"]}
    write_json(stage / "params.json", {**params, "refits": [everything, *refits], "out_dir": str(stage / "refits")})
    r_bridge.run(ctx.envs.rscript(), stage / "params.json", ctx.log("sensitivity"), script=R_SCRIPT)
    alpha, limit, result = params["alpha"], params["log2fc_threshold"], {}
    names = {r["id"]: "without " + "+".join(r["left_out"]) for r in refits}
    for name in primary["contrasts"]:
        head, full = read_table(p.path("results", "deseq2", name, "full_results.tsv"))
        n = head.index("padj") + 1
        head2, again = read_table(stage / "refits" / f"all.{name}.tsv")
        if head[:n] != head2 or {g: x[:n] for g, x in full.items()} != again:
            raise PipelineError(f"repeating the primary test did not give the primary results ({name})",
                                cause="another version of R or DESeq2 is installed than the one that made them",
                                remedy="run the DESeq2 step again, then repeat this analysis; nothing was written")
        i, j, k = (head.index(c) for c in ("log2FoldChange", "pvalue", "padj"))
        repeats = []
        for r in refits:
            _, t = read_table(stage / "refits" / f"{r['id']}.{name}.tsv")
            repeats.append((names[r["id"]], {g: (number(x[i]), number(x[j]), number(x[k])) for g, x in t.items()}))
        rows = compare({g: (number(x[i]), number(x[k])) for g, x in full.items()}, repeats, alpha, limit)
        write_text(stage / f"genes_{name}.tsv", "\t".join(COLUMNS) + "\n" + "".join(
            "\t".join("NA" if v is None else f"{v:.6g}" if isinstance(v, float) else str(v) for v in x) + "\n" for x in rows))
        sig = [x for x in rows if x[3] != "ns"]
        kept = [x for x in sig if x[5] == f"{len(refits)}/{len(refits)}"]
        result[name] = {"significant_in_primary": len(sig), "same_call_in_every_repeat": len(kept),
                        "judged_in_every_repeat": sum(x[5].endswith(f"/{len(refits)}") for x in sig),
                        "same_direction_wherever_tested": sum(len(set(x[4].split("/"))) == 1 and "/" in x[4] for x in sig),
                        "called_only_without_a_sample": sum(x[3] == "ns" and bool(x[13]) for x in rows)}
    if _inputs(p) != inputs:
        raise PipelineError("the primary results changed while this analysis was running", remedy="start it again")
    summary = {"schema": 1, "pipeline_version": __version__, "made": datetime.now().isoformat(timespec="seconds"),
               "filter_rule": rule, "filter_rule_text": RULES[rule], "alpha": alpha, "log2fc_threshold": limit,
               "formula": d["formula"], "refits": [{k: r[k] for k in ("id", "left_out", "what", "min_samples")} for r in refits],
               "not_possible": skipped, "contrasts": result, "inputs": inputs}
    write_json(stage / "summary.json", summary)
    write_text(stage / "README.txt", explain(summary))
    (stage / "params.json").unlink()
    out = p.path("sensitivity", rule)
    if out.exists():
        workflow.set_aside(p, [out], "new sensitivity analysis")
    out.parent.mkdir(exist_ok=True)
    os.replace(stage, out)
    shutil.rmtree(stage, ignore_errors=True)
    ui.table([(n, c["significant_in_primary"], c["same_call_in_every_repeat"], c["called_only_without_a_sample"])
              for n, c in result.items()],
             ["Comparison", "Significant genes", "Also in every repeat", "Significant only without a sample"], max_col=60)
    print(ui.fill("A gene that is not in every repeat is not wrong: with fewer samples a test finds less. This is no "
                  "reason to leave out a sample."))
    ui.ok(f"written: {p.rel(out)}")
    return out, summary


def explain(s):
    lines = ["SENSITIVITY ANALYSIS: the test repeated without each biological sample in turn", "",
             "The primary results in results/deseq2 were not changed and remain the results of this project.",
             "These tables show whether a statement rests on a single sample. They do not give a probability that a gene",
             "is truly different, and they are no reason to leave out a sample.", "",
             f"Filter: {s['filter_rule_text']}.",
             f"Significant: adjusted p-value below {s['alpha']} and a log2 fold change of at least {s['log2fc_threshold']}.",
             "", "Repeats:"]
    lines += [f"  {r['id']}: without {', '.join(r['left_out'])} ({r['what']}); a gene needs enough reads in "
              f"{r['min_samples']} samples" for r in s["refits"]]
    lines += [f"  not possible: without {', '.join(x['left_out'])}: {x['reason']}" for x in s["not_possible"]]
    n = len(s["refits"])
    lines += ["", "Columns of genes_*.tsv:",
              "  same_direction: 6/6 means that the change had the same sign in 6 of the 6 repeats that tested the gene.",
              f"  same_call: 5/6 means that 5 of 6 repeats came to the same call (up, down or ns). There are {n} repeats; the",
              "    second number is smaller when a repeat gave the gene no adjusted p-value.",
              "  unavailable: no repeat could judge this gene.",
              "  log2fc_min, log2fc_max: smallest and largest change in the repeats; padj_max: largest adjusted p-value.",
              "  not_tested_low_counts, without_p_value, without_adjusted_p_value: repeats that could not judge the gene:",
              "    too few reads; an extreme count or only zeros; removed by the filter of DESeq2 for low mean counts.",
              "  influential_omissions: repeats in which the call changed, or the sign for a significant gene."]
    return "\n".join(lines) + "\n"
