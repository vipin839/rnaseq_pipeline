"""Scientific safeguards: additional tool arguments, and the statement that a library is bulk RNA-seq."""
import gzip
from types import SimpleNamespace

import pytest

from rnaseq_pipeline import UserAbort, config, data_manager, headless, ui, workflow
from rnaseq_pipeline.project import Project


@pytest.mark.parametrize("key,args", [
    ("hisat2_parameters", ["--no-unal"]), ("hisat2_parameters", ["--no-un"]), ("hisat2_parameters", ["-u", "1000"]),
    ("hisat2_parameters", ["-u1000"]), ("hisat2_parameters", ["-S", "/tmp/x.sam"]), ("hisat2_parameters", ["--un-gz=/tmp/x"]),
    ("hisat2_parameters", ["-p", "8"]), ("hisat2_parameters", ["-1", "x.fq"]), ("hisat2_parameters", ["--non-deterministic"]),
    ("fastp_parameters", ["--reads_to_process", "10"]), ("fastp_parameters", ["-m"]), ("fastp_parameters", ["--out1=/x"]),
    ("fastp_parameters", ["--length_required", "50"]), ("fastp_parameters", ["-l50"]),
    ("featurecounts_parameters", ["-O"]), ("featurecounts_parameters", ["-s", "2"]), ("featurecounts_parameters", ["-s2"]),
    ("featurecounts_parameters", ["-f"]), ("featurecounts_parameters", ["-o", "/x"]), ("featurecounts_parameters", ["--fraction"]),
    ("featurecounts_parameters", ["--extraAttributes", "gene_name"]), ("featurecounts_parameters", ["-M"]),
    ("stringtie_parameters", ["--rf"]), ("stringtie_parameters", ["-o /x"]), ("stringtie_parameters", ["-L"]),
    ("hisat2_build", ["-r"]), ("hisat2_build", ["-p", "2"])])
def test_conflicting_arguments_are_refused(key, args):
    cfg = config.load()
    cfg[key]["extra_args"] = args
    errs = config.validate(cfg)
    assert len(errs) == 1 and f"{key}.extra_args: '{args[0]}' cannot be used: " in errs[0], errs


@pytest.mark.parametrize("key,args", [
    ("hisat2_parameters", ["-k", "10", "--max-intronlen", "20000", "--score-min", "L,0,-0.6", "--no-softclip", "--seed", "1"]),
    ("hisat2_parameters", ["--rna-strandness", "RF", "-5", "3"]),
    ("fastp_parameters", ["--adapter_sequence", "AGATCGGAAGAGC", "--trim_poly_g", "--dedup"]),
    ("featurecounts_parameters", ["--minOverlap", "10", "--ignoreDup", "--largestOverlap"]),
    ("stringtie_parameters", ["-f", "0.05", "-m", "200"]), ("hisat2_build", ["--snp", "x.snp"])])
def test_other_arguments_still_work(key, args):
    cfg = config.load()
    cfg[key]["extra_args"] = args
    assert config.validate(cfg) == []


def test_fractional_counting_alone_is_refused():
    cfg = config.load()
    cfg["featurecounts_parameters"]["fractional"] = True
    assert "count_multimapping" in config.validate(cfg)[0]


@pytest.mark.parametrize("run,found", [
    ({"library_construction_protocol": "Tissue sections on 10x Visium slides"}, True),
    ({"study_title": "Spatial transcriptomics of the heart"}, True), ({"library_strategy": "snRNA-Seq"}, True),
    ({"sample_title": "liver, Slide-seq"}, True), ({"experiment_title": "single-nucleus transcriptomes"}, True),
    ({"library_strategy": "RNA-Seq", "library_source": "TRANSCRIPTOMIC", "study_title": "Visium-negative root growth"}, False),
    ({"study_title": "Spatial memory in mice, bulk RNA-seq"}, False), ({}, False)])
def test_spatial_and_single_cell_descriptions(run, found):
    assert (data_manager.single_cell_reason(run) is not None) == found


@pytest.fixture
def ctx(tmp_path, monkeypatch):
    p = Project.create("lib", tmp_path)
    for s, a, b in (("s1", 28, 91), ("s2", 100, 100)):
        for m, n in (("R1", a), ("R2", b)):
            with gzip.open(p.path("data", "fastq", f"{s}_{m}.fastq.gz"), "wt") as f:
                f.write(f"@r\n{'A' * n}\n+\n{'I' * n}\n")
        p.add_sample(s, source="local", layout="PAIRED", r1=f"data/fastq/{s}_R1.fastq.gz", r2=f"data/fastq/{s}_R2.fastq.gz")
    c = SimpleNamespace(project=p, samples=p.active_samples(), asked=[], reply=True)

    def ask(prompt, default=False, key=None, extra=None):
        c.asked.append((key, default, extra))
        return c.reply
    monkeypatch.setattr(ui, "ask_yes_no", ask)
    return c


def test_bulk_is_stated_once_and_again_for_other_reads(ctx):
    workflow.require_bulk(ctx)
    workflow.require_bulk(ctx)
    (key, default, extra), = ctx.asked
    assert key == "library.confirm_bulk" and default is False and key in headless.DECISION_KEYS
    assert "nothing is known about the library" in extra["evidence"][0] and "s1 is only 24 to 32" in extra["evidence"][1]
    p = ctx.project
    assert Project.open(p.root).state["library_declaration"]["library"] == "bulk"
    p.samples["s1"]["r1"] = "data/fastq/other_R1.fastq.gz"            # another file for the same name
    p.add_sample("s3", source="ena", accession="SRR1", metadata={"library_strategy": "RNA-Seq"})
    ctx.samples = p.active_samples()
    workflow.require_bulk(ctx)
    assert ctx.asked[1][2]["samples"] == ["s1", "s3"]


def test_bulk_is_not_asked_again_after_the_download_unless_the_reads_show_a_reason(ctx):
    """s1 has a mate of 28 bases, as single-cell kits have; that can be seen only when the reads are there."""
    p = ctx.project
    files = {s: (r["r1"], r["r2"]) for s, r in p.samples.items()}
    for i, r in enumerate(p.samples.values()):
        r.update(source="sra", accession=f"SRR{i}", r1=None, r2=None)
    workflow.require_bulk(ctx)
    assert ctx.asked[0][2]["samples"] == ["s1", "s2"]
    for s, (a, b) in files.items():
        p.samples[s].update(r1=a, r2=b)
    workflow.require_bulk(ctx)
    workflow.require_bulk(ctx)
    assert [x[2]["samples"] for x in ctx.asked[1:]] == [["s1"]]
    p.samples["s2"]["accession"] = "SRR9"                              # another run for the same name
    workflow.require_bulk(ctx)
    assert ctx.asked[-1][2]["samples"] == ["s2"]


def test_no_is_not_recorded_and_stops(ctx):
    ctx.reply = False
    with pytest.raises(UserAbort):
        workflow.require_bulk(ctx)
    assert not ctx.project.state.get("library_declaration")


def test_spec_with_another_library_type_is_refused(tmp_path):
    with pytest.raises(headless.ContractError, match="not supported"):
        headless.create_project({"contract_version": 1, "name": "x", "library_type": "spatial"}, tmp_path, config.load())
