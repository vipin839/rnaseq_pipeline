"""Real DESeq2 runs on small simulated count matrices: replaced outliers, batch designs, and edited result tables."""
import json
import math
import random
import shutil
from pathlib import Path

import pytest
from conftest import RSCRIPT

from rnaseq_pipeline import PipelineError, config, design, r_bridge
from rnaseq_pipeline.project import Project

pytestmark = pytest.mark.skipif(RSCRIPT is None, reason="Rscript with DESeq2 not available")


def _poisson(rng, mean):
    if mean > 50:
        return max(0, round(rng.gauss(mean, math.sqrt(mean))))
    limit, k, p = math.exp(-mean), 0, 1.0
    while True:
        p *= rng.random()
        if p <= limit:
            return k
        k += 1


def make_project(tmp_path, groups, outliers=(), batch=None, genes=300, seed=11):
    """groups: {level: n}; outliers: [(gene index, sample index, count)]; batch: list of batch labels per sample.
    Every 10th gene is changed 4-fold. With a batch, half of these genes have a strong batch effect as well."""
    rng = random.Random(seed)
    level = [g for g, n in groups.items() for _ in range(n)]
    samples = [f"{g}{i + 1}" for g, n in groups.items() for i in range(n)]
    depth = [rng.uniform(0.7, 1.4) for _ in samples]
    rows = {}
    for i in range(genes):
        base = math.exp(rng.uniform(math.log(40), math.log(2000)))
        row = []
        for j in range(len(samples)):
            mu = base * depth[j]
            if i % 10 == 0 and level[j] == "Mut":
                mu *= 4 if i % 20 == 0 else 0.25
            if batch and i % 10 == 0 and batch[j] == "b2":
                mu *= 0.02 if i % 20 == 0 else 50
            row.append(_poisson(rng, mu * rng.gammavariate(20, 1 / 20)))
        rows[f"G{i:03d}"] = row
    for g, s, value in outliers:
        rows[f"G{g:03d}"][s] = value
    p = Project.create("sim", tmp_path)
    p.state["reference"] = {"label": "simulated"}
    with open(p.path("counts", "gene_count_matrix.tsv"), "w") as f:
        f.write("Gene_ID\t" + "\t".join(samples) + "\n")
        f.writelines(g + "\t" + "\t".join(map(str, r)) + "\n" for g, r in rows.items())
    table = design.new_table(samples)
    for j, s in enumerate(samples):
        table["rows"][s]["condition"] = level[j]
        if batch:
            table["rows"][s]["batch"] = batch[j]
    if batch:
        table["columns"].append("batch")
    design.save_confirmed(p, table, "~ batch + condition" if batch else "~ condition", "WT", [("Mut", "WT")])
    cfg = config.load()
    cfg.update(plot_formats=["png"], plot_dpi=50, lfc_shrinkage="none")
    params = r_bridge.build_params(p, cfg, design.confirmed_design(p))
    if hasattr(r_bridge, "run_staged"):
        stage = r_bridge.run_staged(p, RSCRIPT, params, tmp_path / "r.log")
        for parts in r_bridge.RESULT_FOLDERS:
            shutil.rmtree(p.path(*parts))
            (stage / Path(*parts)).rename(p.path(*parts))
    else:
        r_bridge.run(RSCRIPT, r_bridge.write_params(p, params), tmp_path / "r.log")
    return p, params


def replacements(p):
    lines = (p.path("results", "deseq2") / "replacements.tsv").read_text().splitlines()
    return [dict(zip(lines[0].split("\t"), x.split("\t"))) for x in lines[1:]]


@pytest.mark.parametrize("groups,sample,batch,replaced", [
    ({"WT": 7, "Mut": 7}, 2, None, True),
    ({"WT": 8, "Mut": 8}, 10, None, True),
    ({"WT": 6, "Mut": 6}, 2, None, False),
    ({"WT": 9, "Mut": 3}, 2, None, True),                      # outlier in the group that is large enough
    ({"WT": 9, "Mut": 3}, 10, None, False),                    # and in the one that is not
    ({"WT": 14, "Mut": 14}, 2, (["b1"] * 7 + ["b2"] * 7) * 2, True),
    ({"WT": 8, "Mut": 8}, 2, (["b1"] * 4 + ["b2"] * 4) * 2, False),   # 8 per group, but only 4 per batch and group
], ids=["7v7", "8v8", "6v6", "9v3-large", "9v3-small", "batch-7-per-cell", "batch-4-per-cell"])
def test_outlier_replacement_is_accepted_only_where_deseq2_does_it(tmp_path, groups, sample, batch, replaced):
    p, params = make_project(tmp_path, groups, outliers=[(3, sample, 400_000)], batch=batch)
    assert r_bridge.validate_outputs(p, params)
    assert ("G003" in {r["gene_id"] for r in replacements(p)}) == replaced


def test_without_outliers_nothing_is_recorded(tmp_path):
    p, params = make_project(tmp_path, {"WT": 7, "Mut": 7})
    summary = r_bridge.validate_outputs(p, params)
    assert summary["replacement_count"] == len(replacements(p)) == 0


def _edit(path, fn):
    lines = [x.split("\t") for x in path.read_text().splitlines()]
    fn(lines[0], lines[1:], lines)
    path.write_text("".join("\t".join(x) + "\n" for x in lines))


def test_edited_results_are_refused(tmp_path):
    p, params = make_project(tmp_path, {"WT": 7, "Mut": 7}, outliers=[(3, 2, 400_000)])
    out = p.path("results", "deseq2")
    rep, contrast = out / "replacements.tsv", out / "condition_Mut_vs_WT"
    full, up = contrast / "full_results.tsv", contrast / "upregulated.tsv"

    def cell(column, fn, row=0):
        def edit(head, rows, _):
            rows[row][head.index(column)] = fn(rows[row][head.index(column)])
        return edit

    def swap(_, rows, lines):
        lines[1], lines[2] = lines[2], lines[1]

    def padj_between_neighbours(head, rows, _):              # still in order and not significant
        k = head.index("padj")
        i = next(i for i in range(len(rows) - 1) if 0.05 < float(rows[i][k]) < float(rows[i + 1][k]))
        rows[i][k] = repr((float(rows[i][k]) + float(rows[i + 1][k])) / 2)
    cases = [
        (rep, cell("fitted", lambda v: str(int(v) + 1)), "trimmed mean"),
        (rep, cell("original", lambda v: str(int(v) - 1)), "count matrix"),
        (rep, cell("sample", lambda v: "WT4"), "count matrix"),
        (rep, cell("gene_id", lambda v: "G004"), "count matrix"),
        (rep, cell("cooks", lambda v: "0.5"), "Cook"),
        (rep, lambda h, r, lines: lines.pop(), "replacement"),
        (rep, lambda h, r, lines: lines.append(list(lines[1])), "replacement"),
        (up, cell("log2FoldChange", lambda v: repr(-float(v))), "differs from full_results"),
        (up, cell("padj", lambda v: "0.9"), "differs from full_results"),
        (up, lambda h, r, lines: lines[-1].pop(), "incomplete"),
        (up, swap, "order"),
        (contrast / "top_upregulated.tsv", swap, "order"),
        (full, cell("padj", lambda v: "banana"), "neither a number nor NA"),
        (full, cell("stat", lambda v: "Inf"), "neither a number nor NA"),
        (full, cell("pvalue", lambda v: repr(float(v) * 1.5), row=-1), "statistic"),
        (full, padj_between_neighbours, "Benjamini-Hochberg"),
        (full, cell("regulation", lambda v: "up", row=-1), "regulation"),
        (full, lambda h, r, lines: lines.append(list(lines[-1])), "rows"),
    ]
    assert r_bridge.validate_outputs(p, params)
    accepted = []
    for path, edit, expect in cases:
        good = path.read_text()
        _edit(path, edit)
        try:
            r_bridge.validate_outputs(p, params)
            accepted.append((path.name, expect))
        except PipelineError as e:
            assert expect in str(e), str(e)
        path.write_text(good)
    assert not accepted
    assert r_bridge.validate_outputs(p, params)                # every original is valid again


def test_direction_is_judged_within_batches(tmp_path):
    """Most Mut samples are in the batch that lowers the raised genes 50-fold: the raw group means point the wrong
    way, DESeq2's batch-adjusted fold change does not. The correct result must pass and the swapped one must not."""
    batch = ["b1"] * 7 + ["b2"] + ["b1"] + ["b2"] * 7
    p, params = make_project(tmp_path, {"WT": 8, "Mut": 8}, batch=batch)
    check = r_bridge.validate_outputs(p, params)["contrasts"]["condition_Mut_vs_WT"]["direction_check"]
    assert check["genes"] >= 20 and check["agreeing"] == check["genes"]
    data = r_bridge.load_summary(p, params)
    f = p.path("results", "deseq2", "condition_Mut_vs_WT", "full_results.tsv")

    def flip(head, rows, _):
        for r in rows:
            for k in ("log2FoldChange", "stat"):
                r[head.index(k)] = repr(-float(r[head.index(k)]))
    _edit(f, flip)
    assert any("direction" in x for x in r_bridge.independent_checks(params, data))


def test_moved_project_uses_its_own_plots(tmp_path):
    p, params = make_project(tmp_path / "a", {"WT": 3, "Mut": 3})
    shutil.move(p.root, tmp_path / "b")
    moved = Project.open(tmp_path / "b")
    summary = r_bridge.validate_outputs(moved, params)
    assert str(tmp_path / "a") not in json.dumps(summary)
    next(moved.path("results", "plots").rglob("*.png")).unlink()
    with pytest.raises(PipelineError, match="plot"):
        r_bridge.validate_outputs(moved, params)
