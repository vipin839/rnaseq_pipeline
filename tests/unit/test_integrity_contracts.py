"""Checks of file and table integrity: no edit, mix-up or malformed table may pass as a valid result."""
import os
from pathlib import Path

import pytest

from rnaseq_pipeline import PipelineError, checkpoint, featurecounts, r_bridge
from rnaseq_pipeline.project import Project


def read_summary(tmp_path, body):
    f = tmp_path / "counts.summary"
    f.write_text(body, encoding="utf-8")
    bams = [Path("/new/A.sorted.bam"), Path("/new/B.sorted.bam")]
    return featurecounts.parse_summary(f, bams, ["A", "B"])


HEAD = "Status\t/old/A.sorted.bam\t/old/B.sorted.bam\n"


def test_summary_relocation_control(tmp_path):
    result = read_summary(tmp_path, HEAD + "Assigned\t12\t12\nUnassigned_NoFeatures\t3\t4\n")
    assert (result["A"]["total"], result["B"]["total"]) == (15, 16)


@pytest.mark.parametrize("bad", [
    "Status\tB.sorted.bam\tA.sorted.bam\nAssigned\t12\t12\nUnassigned_NoFeatures\t3\t4\n",
    "Status\tA.sorted.bam\tA.sorted.bam\nAssigned\t12\t12\n",
    HEAD + "Assigned\t11\t10\nAssigned\t12\t12\n",
    HEAD + "Unassigned_NoFeatures\t15\t16\n",
    HEAD + "Assigned\t12\t12\nUnassigned_NoFeatures\t-1\t0\n",
    HEAD + "Assigned\t12\t12\t13\n",
], ids=["swapped-equal-assigned", "repeated-bam", "duplicate-status", "missing-assigned",
        "negative-category", "extra-column"])
def test_summary_rejects_malformed_or_misidentified_data(tmp_path, bad):
    with pytest.raises(PipelineError):
        read_summary(tmp_path, bad)


def test_assigned_share_is_given_per_read_and_the_main_loss_is_named(tmp_path):
    """Reads with several places are counted several times in the summary (numbers of a real library, half of it rRNA)."""
    body = HEAD + "Assigned\t305556\t900\nUnassigned_MultiMapping\t1314917\t0\nUnassigned_NoFeatures\t69749\t0\n"
    v = read_summary(tmp_path, body)
    featurecounts.add_input_share(v, {"A": 753380, "B": 1000})
    assert v["A"]["assigned_pct"] == 18.08 and v["A"]["input"] == 753380 and v["A"]["assigned_input_pct"] == 40.56
    assert v["B"]["assigned_input_pct"] == 90.0
    text = featurecounts.main_loss(v["A"])
    assert "several places" in text and "ribosomal RNA" in text
    assert "outside" in featurecounts.main_loss({"Unassigned_NoFeatures": 9, "Unassigned_MultiMapping": 3})
    assert featurecounts.main_loss(v["B"]) == ""
    featurecounts.add_input_share(v, {"A": None})                     # number of reads unknown: nothing is invented
    assert "assigned_input_pct" not in read_summary(tmp_path, body)["A"]


@pytest.mark.parametrize("bad", ["NaN", "Inf"])
def test_featurecounts_rejects_nonfinite_cells(tmp_path, bad):
    f = tmp_path / "counts.txt"
    f.write_text("# Program:featureCounts v2\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tA.bam\n"
                 f"G1\t1\t1\t12\t+\t12\t{bad}\n", encoding="utf-8")
    with pytest.raises(PipelineError):
        featurecounts.parse(f, ["A.bam"])


def row(**updates):
    return {"gene_id": "G", "padj": "0.01", "log2FoldChange": "2.0", "regulation": "up", **updates}


def test_exact_threshold_and_na_control():
    assert not r_bridge.check_threshold_sets(
        [row(padj="0.05", regulation="ns"), row(gene_id="H", padj="NA", regulation="ns")],
        [], [], [], 0.05, 1.0)
    hit = row(log2FoldChange="1")
    assert not r_bridge.check_threshold_sets([hit], [hit], [], [hit], 0.05, 1.0)


def test_wrong_nonhit_label_must_be_reported():
    assert r_bridge.check_threshold_sets([row(padj="0.6")], [], [], [], 0.05, 1.0)


@pytest.mark.parametrize("field,value", [("log2FoldChange", "-8.0"), ("padj", "0.9")])
def test_correct_gene_id_with_corrupted_subset_values(field, value):
    assert r_bridge.check_threshold_sets([row()], [row(**{field: value})], [], [row()], 0.05, 1.0)


def test_deep_checkpoint_finds_middle_edit(tmp_path, monkeypatch):
    # Versions up to 1.1.2 hashed only both ends of files above HASH_LIMIT.
    monkeypatch.setattr(checkpoint, "HASH_LIMIT", 1024, raising=False)
    project = Project.create("deep", tmp_path)
    target = project.path("results", "tables", "example.bin")
    block = getattr(checkpoint, "QUICK_BLOCK", 4096)
    target.write_bytes(b"A" * (2 * block + 1))
    cp = checkpoint.Checkpoints(project)
    cp.write("demo", [target])
    assert not cp.verify_files("demo", deep=True)
    st = target.stat()
    with target.open("r+b") as fh:
        fh.seek(block)
        fh.write(b"B")
    os.utime(target, ns=(st.st_atime_ns, st.st_mtime_ns))
    assert cp.verify_files("demo", deep=True), "same-size change at the center escaped the deep check"


def test_invalidations_keep_distinct_evidence(tmp_path, monkeypatch):
    monkeypatch.setattr(checkpoint, "now", lambda: "2026-01-01T01:02:03")
    project = Project.create("history", tmp_path)
    cp = checkpoint.Checkpoints(project)
    for revision in [1, 2]:
        cp.write("demo", [], params={"revision": revision})
        cp.invalidate("demo", "changed")
    assert len(list(cp.dir.glob("demo.invalid.*.json"))) == 2
