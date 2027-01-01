"""The report: hostile text stays text, missing values stay missing, large results stay usable, numbers are re-derived."""
import json
import re
from types import SimpleNamespace

import pytest

from rnaseq_pipeline import config, report_manager, report_parts
from rnaseq_pipeline.project import Project

HEAD = ["gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "regulation"]
EVIL = "</script><script>alert(1)</script>"


def make(tmp_path, genes, up=("g1",), counts=None):
    """A project with the result files of one comparison; genes: {id: (baseMean, lfc, p, padj)} as text."""
    p = Project.create("rep", tmp_path)
    p.state["design"] = {"variable_of_interest": "group", "contrasts": [["T", "C"]], "formula": "~ group",
                         "sample_runs": {"s1": ["s1a", "s1b"], "s2": ["s2"], "s3": ["s3"], "s4": ["s4"]}}
    for s in ("s1a", "s1b", "s2", "s3", "s4"):
        p.add_sample(s, source="local")
    d = p.path("results", "deseq2", "group_T_vs_C")
    d.mkdir(parents=True)
    with open(d / "full_results.tsv", "w") as f:
        f.write("\t".join(HEAD) + "\n")
        for g, (bm, fc, pv, pa) in genes.items():
            f.write("\t".join([g, bm, fc, "0.1", "1", pv, pa, "up" if g in up else "ns"]) + "\n")
    p.path("counts", "sample_metadata.tsv").write_text("sample\tgroup\ns1\tT\ns2\tT\ns3\tC\ns4\tC\n")
    with open(p.path("results", "deseq2", "normalized_counts.tsv"), "w") as f:
        f.write("Gene_ID\ts4\ts3\ts2\ts1\n" + "".join(f"{g}\t4.5\t3\t2\t0\n" for g in genes))
    summary = {"contrasts": {"group_T_vs_C": {"numerator": "T", "denominator": "C", "genes_tested": len(genes),
                                              "significant": len(up), "up": len(up), "down": 0}},
               "genes_input": len(genes) + 7, "min_samples_filter": 2, "alpha": 0.05}
    return p, summary


def test_hostile_names_cannot_leave_the_data_block(tmp_path):
    genes = {EVIL: ("1", "2", "0.01", "0.02"), "=cmd|' /C calc'!A0": ("1", "-2.5", "0.5", "0.6"), "g&<!--": ("1", "0", "1", "1")}
    p, summary = make(tmp_path, genes, up=(EVIL,))
    data = report_parts.explorer_data(p, summary, {EVIL: "<img src=x onerror=alert(1)>"})
    text = report_parts.embed(data)
    assert "<" not in text and ">" not in text and "&" not in text
    assert json.loads(text) == data and data["contrasts"][0]["rows"][1][2] == -2.5
    page = f"<html><script type='application/json' id='gene-data'>{text}</script></html>"
    assert report_parts.embedded(page) == data


def test_control_characters_are_removed_from_html():
    assert report_parts.esc("a\x1b[31mred\x07 <b>'\"&") == "a[31mred &lt;b&gt;&#x27;&quot;&amp;"
    assert report_parts.esc(None) == "" and report_parts.esc(0) == "0"


def test_missing_values_are_not_zero_and_samples_keep_their_counts(tmp_path):
    p, summary = make(tmp_path, {"g1": ("5", "3", "0.001", "0.002"), "g2": ("1", "0", "NA", "NA"), "g3": ("0.5", "1", "0", "NA")})
    d = report_parts.explorer_data(p, summary)
    rows = {r[0]: r for r in d["contrasts"][0]["rows"]}
    assert rows["g2"][3:5] == [None, None] and rows["g3"][3:5] == [0.0, None] and rows["g2"][2] == 0.0
    assert [s["id"] for s in d["samples"]] == ["s1", "s2", "s3", "s4"]
    assert d["counts"]["g1"] == [0.0, 2.0, 3.0, 4.5]                  # by name, not by position in the file


def test_every_gene_is_accounted_for(tmp_path):
    genes = {"g1": ("5", "3", "0.001", "0.002"), "g2": ("1", "0", "NA", "NA"), "g3": ("1", "1", "0.4", "NA"),
             "g4": ("9", "0.1", "0.002", "0.004"), "g5": ("9", "0.1", "0.9", "0.95")}
    p, summary = make(tmp_path, genes)
    n = {w: x for w, x, _ in report_parts.fate(p, summary, "group_T_vs_C", 0.05)}
    assert list(n.values()) == [12, 7, 5, 1, 1, 2, 1], n


def test_biological_samples_and_runs_are_counted_separately(tmp_path):
    p, summary = make(tmp_path, {"g1": ("5", "3", "0.001", "0.002")})
    ctx = SimpleNamespace(project=p, cfg=config.load(), samples=p.active_samples())
    text = report_manager._summary(ctx, summary, False)
    assert "T: 2 biological samples (3 sequencing runs), C: 2 biological samples" in text
    assert "Three or more per group" in text and "1</span>" not in text and "1 are higher" in text


def test_no_significant_gene_is_not_called_no_effect(tmp_path):
    p, summary = make(tmp_path, {"g1": ("5", "0", "0.9", "0.9")}, up=())
    ctx = SimpleNamespace(project=p, cfg=config.load(), samples=p.active_samples())
    assert "does not show that the groups are the same" in report_manager._summary(ctx, summary, False)


@pytest.mark.parametrize("asked,used,noted", [("apeglm", "normal", True), ("apeglm", "apeglm", False)])
def test_other_shrinkage_than_asked_is_stated(tmp_path, asked, used, noted):
    p, summary = make(tmp_path, {"g1": ("5", "3", "0.001", "0.002")})
    summary["contrasts"]["group_T_vs_C"]["shrinkage"] = used
    ctx = SimpleNamespace(project=p, cfg={**config.load(), "lfc_shrinkage": asked}, samples=p.active_samples())
    assert ("not 'apeglm' as chosen" in report_manager._summary(ctx, summary, False).replace("&#x27;", "'")) == noted


def test_large_result(tmp_path):
    genes = {f"gene{i:06d}": (str(i), "0.1", "0.5", "0.6") for i in range(60_000)}
    p, summary = make(tmp_path, genes, up=())
    d = report_parts.explorer_data(p, summary)
    assert len(d["contrasts"][0]["rows"]) == 60_000 and len(d["counts"]) == 60_000
    assert len(report_parts.embed(d)) < 8_000_000


def test_above_the_size_limit_only_significant_genes_are_embedded_and_this_is_said(tmp_path, monkeypatch):
    monkeypatch.setattr(report_parts, "MAX_ROWS", 2)
    monkeypatch.setattr(report_parts, "MAX_COUNTS", 1)
    p, summary = make(tmp_path, {f"g{i}": ("5", "3", "0.001", "0.002") for i in range(4)})
    d = report_parts.explorer_data(p, summary)
    assert [r[0] for r in d["contrasts"][0]["rows"]] == ["g1"] and d["counts"] is None
    assert "Only significant genes" in d["contrasts"][0]["meaning"]


def test_page_uses_nothing_from_the_internet():
    for f in ("report.css", "report.js"):
        text = report_parts.asset(f)
        assert not re.search(r"https?://|@import|url\(|fetch\(|XMLHttp|innerHTML|eval\(", text), f


@pytest.mark.parametrize("look", ["", "dark", "contrast"])
def test_colours_have_enough_contrast(look):
    css = report_parts.asset("report.css")
    block = re.search(r":root" + (rf"\[data-look={look}\]" if look else "") + r"\{([^}]*)\}", css).group(1)
    c = dict(re.findall(r"--(\w+):(#[0-9a-f]{3,6})", block))

    def light(h):
        h = h[1:] if len(h) == 7 else "".join(x * 2 for x in h[1:])
        v = [int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)]
        v = [x / 12.92 if x <= 0.03928 else ((x + 0.055) / 1.055) ** 2.4 for x in v]
        return 0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2]
    for name in ("text", "muted", "accent", "up", "down", "ok", "warn", "bad"):
        for back in ("bg", "panel"):
            a, b = sorted((light(c[name]), light(c[back])), reverse=True)
            assert (a + 0.05) / (b + 0.05) >= (7 if look == "contrast" else 4.5), (name, back)


def test_gene_list_in_the_page_is_compared_with_the_tables(tmp_path):
    p, summary = make(tmp_path, {"g1": ("5", "3", "0.001", "0.002"), "g2": ("1", "0", "NA", "NA")})
    f = tmp_path / "summary.json"
    f.write_text(json.dumps(summary))
    section = "<section id='explorer'></section>"

    def page(data):
        return section + f"<script type='application/json' id='gene-data'>{report_parts.embed(data)}</script>"
    data = report_parts.explorer_data(p, summary)
    assert report_manager.gene_list_problems(page(data), p, f) == []
    assert report_manager.gene_list_problems("<h1>a report of version 1.1.2</h1>", p, f) == []
    assert "missing" in report_manager.gene_list_problems(section, p, f)[0]
    data["contrasts"][0]["rows"][0][2] = 3.1
    assert "differs" in report_manager.gene_list_problems(page(data), p, f)[0]
