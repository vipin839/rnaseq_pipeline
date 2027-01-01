"""Unit tests: path/name/accession validation, config, metadata parsing, count matrix, design, checkpoints,
strandedness parsing, reference compatibility."""

import os

import pytest

from rnaseq_pipeline import (PipelineError, checkpoint, count_matrix, data_manager, design, geo_manager,
                    reference_manager, strandedness)
from rnaseq_pipeline import config as C
from rnaseq_pipeline import validators as V
from rnaseq_pipeline.project import Project


# ---------------- names / paths / accessions ----------------
@pytest.mark.parametrize("bad", ["", " ", "../x", "a/b", "a b", "-x", "x;rm -rf", "$(id)", "a" * 65, ".."])
def test_project_name_rejects(bad):
    with pytest.raises(ValueError):
        V.project_name(bad)


def test_project_name_ok():
    assert V.project_name(" Liver_study-2.v1 ") == "Liver_study-2.v1"


def test_within_blocks_traversal(tmp_path):
    with pytest.raises(ValueError):
        V.within(tmp_path, "../../etc/passwd")
    assert V.within(tmp_path, "a/b") == (tmp_path / "a" / "b").resolve()


@pytest.mark.parametrize("acc,kind", [("SRR1066657", "run"), ("err123456", "run"), ("SRX403442", "experiment"),
                                      ("PRJNA232717", "study"), ("SRP034844", "study"), ("GSE52778", "geo_series"),
                                      ("SAMN02487085", "sample")])
def test_accessions(acc, kind):
    assert V.accession(acc) == (acc.upper(), kind)


@pytest.mark.parametrize("bad", ["SRR12", "XYZ123456", "GSE", "SRR1066657;ls", ""])
def test_bad_accessions(bad):
    with pytest.raises(ValueError):
        V.accession(bad)


def test_accession_list_dedup():
    assert [a for a, _ in V.accession_list("SRR1066657, SRR1066657 SRR1066658")] == ["SRR1066657", "SRR1066658"]


def test_numeric_validators():
    assert V.probability("0.05") == 0.05
    for bad in ("0", "1", "-0.1", "abc", "nan"):
        with pytest.raises(ValueError):
            V.probability(bad)
    with pytest.raises(ValueError):
        V.threads(0, 8)
    with pytest.raises(ValueError):
        V.threads(99, 8)
    assert V.percentage(50) == 50


# ---------------- config ----------------
def test_default_config_valid():
    assert C.validate(C.load(), 8) == []


@pytest.mark.parametrize("key,val", [("alpha", 1.5), ("alpha", 0), ("log2fc_threshold", -1), ("threads", 0),
                                     ("strandedness", "sideways"), ("design_formula", "condition"),
                                     ("design_formula", "~ a*b"), ("quality_gate.adapter_max_percent_trim", 150),
                                     ("fastp_parameters.extra_args", "--foo"), ("top_n_genes", 0)])
def test_invalid_config_values(key, val):
    cfg = C.load()
    C.set_value(cfg, key, val)
    assert C.validate(cfg, 8), f"{key}={val} should be rejected"


def test_reads_that_are_only_adapter_are_not_called_abundant_transcripts(monkeypatch):
    """Empty fragments: FastQC names them in 'Overrepresented sequences', while its adapter curve stays near zero."""
    from rnaseq_pipeline import quality_assessment as qa

    def judge(*rows):
        data = "\n".join([">>Basic Statistics\tpass", "Total Sequences\t1000000", "%GC\t41", ">>END_MODULE",
                          ">>Adapter Content\tpass", "#Position\tIllumina Universal Adapter", "1\t0.2", ">>END_MODULE",
                          ">>Overrepresented sequences\tfail", "#Sequence\tCount\tPercentage\tPossible Source",
                          *("\t".join(r) for r in rows), ">>END_MODULE"])
        monkeypatch.setattr(qa.qc_manager, "read_fastqc_zip", lambda p: ("", data))
        m = qa.metrics_from_fastqc("x.zip")
        r = qa.assess({"s": {"R1": m}}, C.load()["quality_gate"], False)["s"]
        return m, r["status"], " ".join(r["reasons"])
    adapter = ("GATCGGAAGAGC", "24000", "2.40", "TruSeq Adapter, Index 19 (97% over 38bp)")
    m, status, why = judge(adapter, ("GATCGGAAGAGG", "2000", "0.20", "Illumina PCR Primer Index 1 (95% over 24bp)"))
    assert m["adapter_reads_percent"] == 2.6 and status == "REVIEW"
    assert "2.60% of the reads are only adapter" in why and "TruSeq Adapter, Index 19" in why and "abundant" not in why
    _, status, why = judge(("ACGTACGTACGT", "24000", "2.40", "No Hit"))
    assert status == "REVIEW" and "abundant transcripts" in why and "adapter" not in why
    _, status, why = judge(adapter, ("ACGTACGTACGT", "24000", "2.40", "No Hit"))
    assert "only adapter" in why and "abundant transcripts" in why
    assert judge(("GATCGGAAGAGC", "4000", "0.40", "TruSeq Adapter, Index 19 (97% over 38bp)"))[1] == "PASS"


# ---------------- sample detection / metadata parsing ----------------
def test_pairing(tmp_path):
    for n in ["A_R1.fastq.gz", "A_R2.fastq.gz", "B_S2_L001_R1_001.fastq.gz", "B_S2_L001_R2_001.fastq.gz",
              "C_1.fq.gz", "C_2.fq.gz"]:
        (tmp_path / n).write_bytes(b"")
    s = data_manager.pair_files(data_manager.find_fastqs([tmp_path]))
    assert [x["id"] for x in s] == ["A", "B_S2_L001", "C"]
    assert all(x["r2"] is not None for x in s)
    assert s[1]["bio_unit"] == "B"


def test_mixed_layout_rejected(tmp_path):
    for n in ["A_R1.fastq.gz", "A_R2.fastq.gz", "B.fastq.gz"]:
        (tmp_path / n).write_bytes(b"")
    with pytest.raises(PipelineError):
        data_manager.pair_files(data_manager.find_fastqs([tmp_path]))


def test_geo_soft_parsing():
    text = ("^SAMPLE = GSM1\n!Sample_title = ctrl_rep1\n!Sample_characteristics_ch1 = treatment: none\n"
            "!Sample_relation = SRA: https://www.ncbi.nlm.nih.gov/sra?term=SRX384345\n"
            "^SAMPLE = GSM2\n!Sample_title = dex_rep1\n!Sample_characteristics_ch1 = treatment: dex\n")
    s = geo_manager.parse_soft(text)
    assert s[0]["gsm"] == "GSM1" and s[0]["srx"] == ["SRX384345"] and s[1]["characteristics"]["treatment"] == "dex"


# ---------------- count matrix ----------------
def _write(path, text):
    path.write_text(text)
    return path


def test_count_matrix_ok(tmp_path):
    f = _write(tmp_path / "m.tsv", "Gene_ID\tA\tB\ng1\t1\t2\ng2\t0\t5\n")
    info = count_matrix.validate_file(f, ["A", "B"], 2)
    assert info["library_sizes"] == {"A": 1, "B": 7}


@pytest.mark.parametrize("body,err", [
    ("Gene_ID\tA\tB\ng1\t1\t-2\n", "negative"), ("Gene_ID\tA\tB\ng1\t1\t2.5\n", "non-integer"),
    ("Gene_ID\tA\tB\ng1\t1\tNA\n", "missing"), ("Gene_ID\tA\tB\ng1\t1\t2\ng1\t3\t4\n", "duplicate gene"),
    ("Gene_ID\tA\tA\ng1\t1\t2\n", "duplicate sample"), ("Gene_ID\tA\tLength\ng1\t1\t2\n", "annotation columns"),
    ("Gene_ID\tA\tB\ng1\t0\t2\n", "zero total"), ("Gene_ID\tA\tB\ng1\t1\n", "wrong number")])
def test_count_matrix_rejects(tmp_path, body, err):
    f = _write(tmp_path / "m.tsv", body)
    with pytest.raises(PipelineError) as e:
        count_matrix.validate_file(f)
    assert err in str(e.value)


def test_sample_matching():
    assert count_matrix.check_metadata_match(["A", "B"], ["A", "B"]) == []
    assert count_matrix.check_metadata_match(["A", "B"], ["B", "A"])  # order
    assert "not in metadata" in count_matrix.check_metadata_match(["A", "B", "C"], ["A", "B"])[0]


# ---------------- design ----------------
def table(rows, cols=("condition",)):
    return {"columns": list(cols), "rows": {s: dict(zip(cols, v)) for s, v in rows.items()}}


def test_design_valid():
    t = table({"a": ("C",), "b": ("C",), "c": ("T",), "d": ("T",)})
    assert design.validate(t, "~ condition", "C", [("T", "C")]) == []


def test_design_requires_replicates():
    t = table({"a": ("C",), "b": ("C",), "c": ("T",)})
    assert any("replicates" in p for p in design.validate(t, "~ condition", "C", [("T", "C")]))


def test_comparisons_that_would_share_a_folder_are_refused():
    t = table({f"{level}{i}": (level,) for level in ("a", "b_vs_c", "a_vs_b", "c") for i in (1, 2)})
    probs = design.validate(t, "~ condition", "c", [("a", "b_vs_c"), ("a_vs_b", "c")])
    assert probs == ["two comparisons would share the result folder 'condition_a_vs_b_vs_c'; remove one or rename a group"]
    assert design.validate(t, "~ condition", "c", [("a", "c"), ("a", "c")])
    assert not design.validate(t, "~ condition", "c", [("a", "c"), ("c", "a")])


def test_design_confounded_batch():
    t = table({"a": ("b1", "C"), "b": ("b1", "C"), "c": ("b2", "T"), "d": ("b2", "T")}, ("batch", "condition"))
    probs = design.validate(t, "~ batch + condition", "C", [("T", "C")])
    assert any("not full rank" in p for p in probs)


def test_design_batch_ok():
    t = table({"a": ("b1", "C"), "b": ("b2", "C"), "c": ("b1", "T"), "d": ("b2", "T"), "e": ("b1", "C"),
               "f": ("b2", "T")}, ("batch", "condition"))
    assert design.validate(t, "~ batch + condition", "C", [("T", "C")]) == []


@pytest.mark.parametrize("formula", ["condition", "~ condition*batch", "~ missing", "~ condition + condition", ""])
def test_design_invalid_formula(formula):
    t = table({"a": ("C",), "b": ("C",), "c": ("T",), "d": ("T",)})
    assert design.validate(t, formula, "C", [])


def test_design_empty_and_bad_level():
    t = table({"a": ("C",), "b": ("",), "c": ("T",), "d": ("1bad",)})
    probs = design.validate(t, "~ condition", "C", [])
    assert any("empty" in p for p in probs) and any("invalid value" in p for p in probs)


def test_design_import_missing_sample(tmp_path):
    t = design.new_table(["A", "B", "C"])
    f = _write(tmp_path / "meta.tsv", "sample\tcondition\nA\tx\nB\ty\n")
    with pytest.raises(PipelineError, match="missing samples"):
        design.import_tsv(t, f)


# ---------------- checkpoints ----------------
def test_checkpoint_tamper_and_cascade(tmp_path):
    p = Project.create("cp", tmp_path)
    cps = checkpoint.Checkpoints(p)
    a = p.path("data", "a.txt")
    a.write_text("hello")
    cps.write("s1", [a], params={"x": 1})
    b = p.path("data", "b.txt")
    b.write_text("world")
    cps.write("s2", [b], depends_on=["s1"])
    assert cps.verify_files("s1") == [] and cps.verify_files("s2") == []
    fp = cps.fingerprint("s1")
    cps.write("s1", [a], params={"x": 1})  # identical re-run -> same fingerprint, downstream stays valid
    assert cps.fingerprint("s1") == fp and cps.verify_files("s2") == []
    a.write_text("HELLO")  # same size, different content
    assert any("content changed" in x or "modified" in x for x in cps.verify_files("s1", deep=True))
    cps.write("s1", [a], params={"x": 1})
    assert any("upstream" in x for x in cps.verify_files("s2"))
    b.unlink()
    assert any("missing" in x for x in cps.verify_files("s2"))


# ---------------- strandedness ----------------
PE = """This is PairEnd Data
Fraction of reads failed to determine: 0.0100
Fraction of reads explained by "1++,1--,2+-,2-+": 0.0200
Fraction of reads explained by "1+-,1-+,2++,2--": 0.9700
"""
UN = PE.replace("0.0200", "0.4900").replace("0.9700", "0.5000")
AMB = PE.replace("0.0200", "0.3000").replace("0.9700", "0.6900")


def test_strandedness_calls():
    assert strandedness.call(strandedness.parse_infer(PE), 0.8, 0.1, 0.5)[0] == "reverse"
    assert strandedness.call(strandedness.parse_infer(UN), 0.8, 0.1, 0.5)[0] == "unstranded"
    assert strandedness.call(strandedness.parse_infer(AMB), 0.8, 0.1, 0.5)[0] is None
    assert strandedness.call(strandedness.parse_infer(""), 0.8, 0.1, 0.5)[0] is None
    c = {"a": ("reverse", "high", ""), "b": ("forward", "high", "")}
    assert strandedness.consensus(c)[0] is None


# ---------------- reference compatibility ----------------
def _fa(path, seqs):
    with open(path, "w") as f:
        for n, s in seqs.items():
            f.write(f">{n}\n{s}\n")
    return path


def _gtf(path, lines):
    path.write_text("".join(f"{c}\tsrc\texon\t{s}\t{e}\t.\t+\t.\tgene_id \"g{i}\"; transcript_id \"t{i}\";\n"
                            for i, (c, s, e) in enumerate(lines)))
    return path


def test_reference_compatible(tmp_path):
    fa = reference_manager.validate_fasta(_fa(tmp_path / "g.fa", {"chr1": "ACGT" * 100}))
    gtf = reference_manager.validate_gtf(_gtf(tmp_path / "a.gtf", [("chr1", 1, 100)]))
    assert reference_manager.check_compatibility(fa, gtf, "X1", "X1") == ([], [])


def test_reference_chr_style_mismatch(tmp_path):
    fa = reference_manager.validate_fasta(_fa(tmp_path / "g.fa", {"chr1": "ACGT" * 100}))
    gtf = reference_manager.validate_gtf(_gtf(tmp_path / "a.gtf", [("1", 1, 100)]))
    errs, _ = reference_manager.check_compatibility(fa, gtf)
    assert errs and "chr1" in errs[0]


def test_reference_assembly_mismatch_by_coordinates(tmp_path):
    # annotation made for a longer chromosome (different assembly) -> coordinates overflow
    fa = reference_manager.validate_fasta(_fa(tmp_path / "g.fa", {"chr1": "ACGT" * 100}))
    gtf = reference_manager.validate_gtf(_gtf(tmp_path / "a.gtf", [("chr1", 300, 900)]))
    errs, _ = reference_manager.check_compatibility(fa, gtf)
    assert any("DIFFERENT assemblies" in e for e in errs)


def test_reference_declared_assembly_mismatch(tmp_path):
    fa = reference_manager.validate_fasta(_fa(tmp_path / "g.fa", {"chr1": "ACGT" * 100}))
    gtf = reference_manager.validate_gtf(_gtf(tmp_path / "a.gtf", [("chr1", 1, 10)]))
    errs, _ = reference_manager.check_compatibility(fa, gtf, "GRCh38", "GRCh37")
    assert any("declared assemblies differ" in e for e in errs)
    assert reference_manager.check_compatibility(fa, gtf, "GRCh38", "hg38")[0] == []


@pytest.mark.parametrize("content,msg", [("", "missing or empty"), ("ACGT\n", "does not start"),
                                          (">a\nACGT\n>a\nAC\n", "duplicate"), (">a\nAC1T\n", "invalid characters")])
def test_bad_fasta(tmp_path, content, msg):
    f = tmp_path / "x.fa"
    f.write_text(content)
    with pytest.raises(PipelineError, match=msg):
        reference_manager.validate_fasta(f)


def test_gff3_rejected(tmp_path):
    f = tmp_path / "x.gtf"
    f.write_text("chr1\tsrc\texon\t1\t10\t.\t+\t.\tID=e1;Parent=t1\n")
    with pytest.raises(PipelineError, match="GFF3"):
        reference_manager.validate_gtf(f)


def test_missing_reference(tmp_path):
    with pytest.raises(PipelineError, match="missing or empty"):
        reference_manager.validate_fasta(tmp_path / "none.fa")
    with pytest.raises(PipelineError, match="missing or empty"):
        reference_manager.validate_gtf(tmp_path / "none.gtf")


def test_bsd_sum_matches_coreutils(tmp_path):
    f = tmp_path / "x.bin"
    f.write_bytes(bytes(range(256)) * 50)
    assert reference_manager.bsd_sum(f) == reference_manager.bsd_sum_fast(f)


# ---------------- bacterial / non-exon annotation ----------------
BACT_GTF = (
    'NC_1\tRefSeq\tgene\t1\t100\t.\t+\t.\tgene_id "b1";\n'
    'NC_1\tRefSeq\tCDS\t1\t99\t.\t+\t0\tgene_id "b1"; transcript_id "t1";\n'
    'NC_1\tRefSeq\tgene\t200\t300\t.\t-\t.\tgene_id "b2";\n'
    'NC_1\tRefSeq\tCDS\t200\t299\t.\t-\t0\tgene_id "b2"; transcript_id "t2";\n'
    'NC_1\tcmsearch\texon\t400\t450\t.\t+\t.\tgene_id "r1"; transcript_id "t3";\n')


def test_bacterial_gtf_counts_cds(tmp_path):
    f = tmp_path / "b.gtf"
    f.write_text(BACT_GTF)
    counts = reference_manager.feature_type_counts(f)
    assert counts == {"gene": 2, "CDS": 2, "exon": 1}
    alt, why = reference_manager.suggest_feature_type(counts, "exon")
    assert alt == "CDS" and "CDS" in why
    g = reference_manager.validate_gtf(f, "gene_id", "CDS")
    assert g["genes"] == 2 and g["feature_type"] == "CDS"


def test_exon_annotation_needs_no_switch(tmp_path):
    f = tmp_path / "e.gtf"
    f.write_text('c1\ts\tgene\t1\t100\t.\t+\t.\tgene_id "g1";\n'
                 'c1\ts\texon\t1\t100\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n')
    counts = reference_manager.feature_type_counts(f)
    assert reference_manager.suggest_feature_type(counts, "exon") == (None, None)


def test_wrong_feature_type_is_rejected(tmp_path):
    f = tmp_path / "b.gtf"
    f.write_text(BACT_GTF.replace('\texon\t', '\tmisc\t'))
    with pytest.raises(PipelineError, match="no 'exon' features"):
        reference_manager.validate_gtf(f, "gene_id", "exon")


def test_ncbi_ftp_path_and_package():
    assert reference_manager.ftp_dir("GCF_000013265.1", "ASM1326v1").endswith(
        "/GCF/000/013/265/GCF_000013265.1_ASM1326v1")
    pkg = reference_manager.ncbi_package({"accession": "GCF_000013265.1", "assembly_name": "ASM1326v1",
                                          "organism": "Escherichia coli UTI89", "genome_bp": 5179971,
                                          "annotation": "RS_2025"})
    assert pkg["genome"]["url"].endswith("GCF_000013265.1_ASM1326v1_genomic.fna.gz")
    assert pkg["annotation"]["url"].endswith("_genomic.gtf.gz") and pkg["checksum"]["type"] == "md5"


# ---------------- NCBI Entrez helpers ----------------
def test_entrez_build_term():
    from rnaseq_pipeline import entrez
    assert entrez.build_term([("biofilm", None), ("Escherichia coli", "Organism"), ("rna seq", "Strategy")]) == \
        'biofilm AND "Escherichia coli"[Organism] AND "rna seq"[Strategy]'
    assert entrez.build_term([("", "Organism"), ("x", None)]) == "x"
    assert entrez.build_term([('"already quoted"', "Title")]) == '"already quoted"[Title]'


def test_entrez_rate_limit_from_config():
    from rnaseq_pipeline import entrez
    entrez.configure({"ncbi": {"email": "a@b.c", "api_key": ""}})
    assert abs(entrez._state["min_interval"] - 1 / 3) < 1e-9
    entrez.configure({"ncbi": {"email": "a@b.c", "api_key": "KEY"}})
    assert abs(entrez._state["min_interval"] - 1 / 10) < 1e-9
    entrez.configure({})
    assert entrez._state["email"] == "" and entrez._state["api_key"] == ""


def test_ncbi_email_validated():
    cfg = C.load()
    C.set_value(cfg, "ncbi.email", "not-an-email")
    assert any("ncbi.email" in e for e in C.validate(cfg, 4))
    C.set_value(cfg, "ncbi.email", "user@example.org")
    assert C.validate(cfg, 4) == []


# ---------------- reference store discovery ----------------
def test_scan_store_finds_prepared_and_plain_folders(tmp_path):
    prepared = tmp_path / "yeast_ensembl_112"
    (prepared / "index").mkdir(parents=True)
    (prepared / "reference_manifest.yaml").write_text("label: R64-1-1 / Ensembl 112\norganism: yeast\n")
    for i in range(1, 9):
        (prepared / "index" / f"genome.{i}.ht2").write_bytes(b"x")
    plain = tmp_path / "ecoli_UTI89"
    plain.mkdir()
    (plain / "a_genomic.fna").write_text(">c\nACGT\n")
    (plain / "a_genomic.gtf").write_text("c\ts\texon\t1\t4\t.\t+\t.\tgene_id \"g\";\n")
    (plain / "b_genomic.fna").write_text(">c\nACGT\n")
    (tmp_path / "empty").mkdir()
    found = {r["dir"].name: r for r in reference_manager.scan_store(tmp_path)}
    assert set(found) == {"yeast_ensembl_112", "ecoli_UTI89"}
    assert found["yeast_ensembl_112"]["kind"] == "prepared" and found["yeast_ensembl_112"]["indexed"]
    assert found["ecoli_UTI89"]["kind"] == "files" and len(found["ecoli_UTI89"]["fastas"]) == 2
    assert "2 FASTA" in found["ecoli_UTI89"]["label"]
    assert reference_manager.scan_store(tmp_path / "does-not-exist") == []


# ---------------- GEO reanalysis / SuperSeries records ----------------
def test_geo_relations_reanalysis_and_superseries():
    head = ("^SERIES = GSE309855\n!Series_type = Third-party reanalysis\n"
            "!Series_relation = Reanalysis of: GSM5975848\n!Series_relation = Reanalysis of: GSM5975849\n"
            "!Series_relation = BioProject: https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1\n")
    rel = geo_manager._relations(head)
    assert rel == {"reanalysis_gsm": ["GSM5975848", "GSM5975849"], "subseries": []}
    sup = "!Series_relation = SuperSeries of: GSE100\n!Series_relation = SuperSeries of: GSE101\n"
    assert geo_manager._relations(sup)["subseries"] == ["GSE100", "GSE101"]


def test_runinfo_record_shape():
    rec = data_manager._runinfo_record({"Run": "SRR1", "Experiment": "SRX1", "LibraryLayout": "PAIRED",
                                        "ScientificName": "Homo sapiens", "spots": "10"})
    assert rec["run_accession"] == "SRR1" and rec["experiment_accession"] == "SRX1"
    assert rec["library_layout"] == "PAIRED" and rec["_files"] == []  # no ENA URLs -> SRA download route


# ---------------- single-cell detection / pilot size ----------------
@pytest.mark.parametrize("run,is_sc", [
    ({"library_source": "TRANSCRIPTOMIC SINGLE CELL"}, True),
    ({"library_source": "TRANSCRIPTOMIC", "library_construction_protocol":
      "Chromium Next GEM Single Cell 3' GEM, Library & Gel Bead Kit v3.1 (10X Genomics)"}, True),
    ({"library_source": "TRANSCRIPTOMIC", "experiment_title": "Drop-seq of retina"}, True),
    ({"library_source": "TRANSCRIPTOMIC", "library_construction_protocol": "TruSeq Stranded mRNA, polyA"}, False),
    ({"library_source": "TRANSCRIPTOMIC", "study_title": "Bulk RNA-seq of liver"}, False),
])
def test_single_cell_detection(run, is_sc):
    assert bool(data_manager.single_cell_reason(run)) is is_sc


def test_pilot_size_limits():
    cfg = C.load()
    for bad in (1, 500, 999):
        C.set_value(cfg, "download.max_reads", bad)
        assert any("max_reads" in e for e in C.validate(cfg, 4)), bad
    for good in (0, 1000, 500000):
        C.set_value(cfg, "download.max_reads", good)
        assert C.validate(cfg, 4) == [], good


# ---------------- F7: independent count reconciliation ----------------
def test_featurecounts_reconcile_invariants():
    from rnaseq_pipeline import featurecounts
    stats = {"A": {"total": 40003, "assigned": 39979}, "B": {"total": 39000, "assigned": 38000},
             "C": {"total": 50000, "assigned": 50001}, "D": {"total": 40500, "assigned": 39000}}
    frag = {"A": 40000, "B": 40000, "C": 40000, "D": 40000}
    rows = {"A": {"secondary": "3", "supplementary": "0"}, "B": {"secondary": "0", "supplementary": "0"},
            "C": {"secondary": "0", "supplementary": "0"}, "D": {"secondary": "10", "supplementary": "0"}}
    errors, warns = featurecounts.reconcile(stats, frag, rows)
    assert not any(e.startswith("A:") for e in errors)            # real synthetic numbers pass
    assert any(e.startswith("B:") and "did not read the whole BAM" in e for e in errors)
    assert any(e.startswith("C:") and "assigned" in e for e in errors)
    assert any(w.startswith("D:") for w in warns) and not any(e.startswith("D:") for e in errors)


def test_count_matrix_sums_checked_against_assigned():
    m = {"A": [10, 5, 0], "B": [1, 2, 3]}
    assert count_matrix.check_against_assigned(m, {"A": 15, "B": 6}) == []
    probs = count_matrix.check_against_assigned(m, {"A": 15, "B": 7})
    assert len(probs) == 1 and "B" in probs[0]
    assert "no featureCounts summary" in count_matrix.check_against_assigned(m, {"A": 15})[0]


def test_technical_replicates_are_summed():
    genes = ["g1", "g2"]
    m = {"S1_L001": [1, 2], "S1_L002": [3, 4], "S2_L001": [5, 6]}
    out = count_matrix.collapse(genes, m, {"S1": ["S1_L001", "S1_L002"], "S2": ["S2_L001"]})
    assert out == {"S1": [4, 6], "S2": [5, 6]}


# ---------------- F8: DESeq2 tables re-derived independently ----------------
def _full():
    rows = [("g_up", "0.001", "2.0", "up"), ("g_down", "0.01", "-1.5", "down"), ("g_small", "0.001", "0.5", "ns"),
            ("g_notsig", "0.2", "3.0", "ns"), ("g_na", "NA", "4.0", "ns"), ("g_edge", "0.04", "1.0", "up")]
    return [{"gene_id": g, "padj": p, "log2FoldChange": l, "regulation": r} for g, p, l, r in rows]


def test_threshold_sets_exact_match_passes():
    from rnaseq_pipeline import r_bridge
    full = _full()
    up = [r for r in full if r["regulation"] == "up"]
    down = [r for r in full if r["regulation"] == "down"]
    assert r_bridge.check_threshold_sets(full, up, down, up + down, 0.05, 1.0) == []


def test_threshold_sets_detect_missing_and_extra_genes():
    from rnaseq_pipeline import r_bridge
    full = _full()
    up_missing_one = [r for r in full if r["gene_id"] == "g_up"]              # g_edge (|lfc| == t) dropped
    down_with_extra = [r for r in full if r["gene_id"] in ("g_down", "g_small")]
    probs = r_bridge.check_threshold_sets(full, up_missing_one, down_with_extra, up_missing_one, 0.05, 1.0)
    assert any("missing from the table" in p and "upregulated" in p for p in probs)
    assert any("do not meet" in p and "downregulated" in p for p in probs)


def test_threshold_sets_detect_wrong_regulation_label():
    from rnaseq_pipeline import r_bridge
    full = _full()
    full[0]["regulation"] = "ns"
    up = [r for r in full if r["gene_id"] in ("g_up", "g_edge")]
    down = [r for r in full if r["gene_id"] == "g_down"]
    assert any("'regulation' column" in p for p in r_bridge.check_threshold_sets(full, up, down, up + down, 0.05, 1))


# ---------------- F9: file fingerprints for the manifest ----------------
def test_fingerprint_is_always_a_full_checksum(tmp_path):
    from rnaseq_pipeline import checkpoint
    big = tmp_path / "big.bin"
    with open(big, "wb") as f:
        f.truncate(60 * 1024 * 1024)
    a = checkpoint.fingerprint(big)
    with open(big, "r+b") as f:
        f.seek(30 * 1024 * 1024)
        f.write(b"X")
    b = checkpoint.fingerprint(big)
    assert a["size"] == b["size"] and len(a["sha256"]) == 64 and a["sha256"] != b["sha256"]


def test_mixed_organisms_refused(tmp_path):
    p = Project.create("orgs", tmp_path)
    runs = [{"run_accession": "SRR0000001", "library_layout": "PAIRED", "scientific_name": "Homo sapiens"},
            {"run_accession": "SRR0000002", "library_layout": "PAIRED", "scientific_name": "Mus musculus"}]
    with pytest.raises(PipelineError, match="2 organisms"):
        data_manager.register_public(p, runs, "ena")
    assert p.samples == {}


def _ctx(tmp_path):
    from rnaseq_pipeline import environment_manager as EM, system_check as SC, workflow
    p = Project.create("ctx", tmp_path)
    cfg = p.config()
    return workflow.Context(p, cfg, EM.Environments(cfg), SC.collect(p.root))


def test_missing_tool_reported_before_stage_starts(tmp_path):
    from rnaseq_pipeline import workflow
    ran = []

    class Needy(workflow.Stage):
        key, title = "needy", "NEEDY"

        def required_tools(self, ctx):
            return ("definitely-not-installed-tool-xyz",)

        def execute(self, ctx):
            ran.append(True)
            return [], {}, {}

    with pytest.raises(PipelineError, match="required software not found.*definitely-not-installed-tool-xyz"):
        workflow.run_stage(_ctx(tmp_path), 1, Needy())
    assert not ran, "the stage must not start when a tool is missing"


def test_alignment_ram_estimate_scales_with_index(tmp_path):
    from rnaseq_pipeline import workflow
    ctx = _ctx(tmp_path)
    idx = tmp_path / "idx"
    idx.mkdir()
    for i in range(1, 9):
        with open(idx / f"genome.{i}.ht2", "wb") as f:
            f.truncate(500_000_000 if i == 1 else 10)          # ~0.5 GB index
    ctx.project.state["reference"] = {"index_prefix": str(idx / "genome")}
    ctx.threads, ctx.mem_gb = 4, 8.0
    need = workflow.AlignmentStage().ram_needed_gb(ctx)
    assert 1.0 < need < 12, need                              # index*1.15 + 0.5 + sort buffers


# ---------------------------------------------------------------- R / environment discovery (CI with micromamba)
def _fake_r_prefix(root, with_deseq2):
    b = root / "bin"
    b.mkdir(parents=True)
    rs = b / "Rscript"
    rs.write_text("#!/bin/sh\n")
    rs.chmod(0o755)
    if with_deseq2:
        (root / "lib" / "R" / "library" / "DESeq2").mkdir(parents=True)
    return rs


def test_rscript_on_path_prefers_the_r_with_deseq2(tmp_path, monkeypatch):
    # the tools env carries a bare R (RSeQC dependency) and comes first on PATH
    from rnaseq_pipeline import environment_manager as EM
    bare = _fake_r_prefix(tmp_path / "tools", with_deseq2=False)
    good = _fake_r_prefix(tmp_path / "r", with_deseq2=True)
    monkeypatch.setenv("PATH", f"{bare.parent}{os.pathsep}{good.parent}")
    assert EM.rscript_on_path() == good
    monkeypatch.setenv("PATH", str(bare.parent))
    assert EM.rscript_on_path() == bare          # no R with DESeq2: report the one that exists (doctor flags it)


def test_envs_found_under_mamba_root_prefix(tmp_path, monkeypatch):
    from rnaseq_pipeline import environment_manager as EM
    root = tmp_path / "micromamba"
    for n in ("rnaseq-tools", "rnaseq-r"):
        (root / "envs" / n / "conda-meta").mkdir(parents=True)
    rs = _fake_r_prefix(root / "envs" / "rnaseq-r", with_deseq2=True)
    monkeypatch.setenv("MAMBA_ROOT_PREFIX", str(root))
    monkeypatch.setenv("PATH", "/usr/bin:/bin")
    envs = EM.Environments({"environment": {"conda_root": str(tmp_path / "no_miniforge")}})
    assert envs.prefix("tools") == root / "envs" / "rnaseq-tools"
    assert envs.rscript() == rs


# ---------------------------------------------------------------- builds that need a newer CPU (SIGILL)
def _sigill_tool(d, name):
    d.mkdir(parents=True, exist_ok=True)
    f = d / name
    f.write_text("#!/bin/sh\nkill -ILL $$\n")      # what an AVX2/BMI2 binary does on an older processor
    f.chmod(0o755)
    return f


def test_cpu_level_from_cpuinfo(tmp_path):
    from rnaseq_pipeline import system_check
    new = tmp_path / "new"
    new.write_text("processor : 0\nflags : fpu sse4_2 avx avx2 bmi1 bmi2 fma movbe abm popcnt\n")
    old = tmp_path / "old"                       # Ivy Bridge: AVX but no AVX2/BMI/FMA
    old.write_text("processor : 0\nflags : fpu sse4_2 avx popcnt\n")
    assert system_check.missing_x86_64_v3(str(new)) == []
    assert system_check.missing_x86_64_v3(str(old)) == ["AVX2", "BMI1", "BMI2", "FMA", "MOVBE", "LZCNT"]
    assert system_check.missing_x86_64_v3(str(tmp_path / "absent")) == []


def test_exit_codes_explained():
    from rnaseq_pipeline import runner
    assert "SIGILL" in runner.describe_exit(-4) and "SIGILL" in runner.describe_exit(132)
    assert "memory" in runner.describe_exit(-9)
    assert runner.describe_exit(1) == "" and runner.describe_exit(0) == ""


def test_sigill_tool_reported_as_cpu_incompatible_with_a_compatible_version(tmp_path, monkeypatch):
    from rnaseq_pipeline import dependency_manager as DM
    _sigill_tool(tmp_path / "bin", "stringtie")
    monkeypatch.setenv("PATH", str(tmp_path / "bin"))
    monkeypatch.setattr(DM, "TOOLS", [t for t in DM.TOOLS if t[0] == "stringtie"])
    monkeypatch.setattr(DM.runner, "which", lambda exe: tmp_path / "bin" / exe)
    (t,) = DM.detect_tools()
    assert t["status"] == "INCOMPATIBLE" and t["cpu_incompatible"]
    assert "SIGILL" in t["note"]
    assert t["install_spec"] == "stringtie=2.2.3"      # not "reinstall": the same build would crash again


def test_pipeline_command_killed_by_sigill_is_explained(tmp_path):
    from rnaseq_pipeline import runner
    tool = _sigill_tool(tmp_path / "bin", "stringtie")
    with pytest.raises(PipelineError) as e:
        runner.run([str(tool)], stage="stringtie")
    assert "SIGILL" in str(e.value) and "--check" in e.value.remedy


# ---------------------------------------------------------------- P0/C1: CPU-aware runtime environment
@pytest.fixture
def old_cpu(tmp_path, monkeypatch):
    from rnaseq_pipeline import environment_manager as EM
    monkeypatch.setattr(EM.system_check, "missing_x86_64_v3", lambda *a, **k: ["AVX2", "BMI2"])
    monkeypatch.setattr(EM, "USER_STATE_DIR", tmp_path / "state")
    return EM


def test_tools_env_for_old_cpu_pins_compatible_stringtie(old_cpu):
    import yaml
    path, changes = old_cpu.env_file("tools")
    assert path.parent == old_cpu.USER_STATE_DIR / "envs"          # never written into the package
    deps = yaml.safe_load(path.read_text())["dependencies"]
    assert "stringtie=2.2.3" in deps and not any(d.startswith("stringtie>") for d in deps)
    shipped = yaml.safe_load(old_cpu.ENV_FILES["tools"].read_text())["dependencies"]
    assert [d for d in deps if not d.startswith("stringtie")] == [d for d in shipped if not d.startswith("stringtie")]
    assert changes == ["stringtie>=2.2 -> stringtie=2.2.3"]


def test_env_file_unchanged_on_modern_cpu_and_for_r(old_cpu, monkeypatch):
    assert old_cpu.env_file("r") == (old_cpu.ENV_FILES["r"], [])     # no R package needs a newer CPU
    monkeypatch.setattr(old_cpu.system_check, "missing_x86_64_v3", lambda *a, **k: [])
    assert old_cpu.env_file("tools") == (old_cpu.ENV_FILES["tools"], [])


def test_create_and_runtime_env_use_the_compatible_file(old_cpu, capsys):
    from rnaseq_pipeline import cli
    envs = old_cpu.Environments({"environment": {}})
    cmd = envs.create_commands("tools")
    assert cmd[cmd.index("-f") + 1].endswith("rnaseq-tools.cpu-compatible.yml")
    assert cli.main(["--runtime-env", "tools"]) == 0
    out = capsys.readouterr()
    assert out.out.strip().endswith("rnaseq-tools.cpu-compatible.yml")   # stdout: only the path
    assert "stringtie=2.2.3" in out.err                                   # explanation on stderr


# ---------------------------------------------------------------- P1/M1: every failure says impact and retry
def test_failure_screen_states_impact_and_retry(capsys):
    from rnaseq_pipeline import ui
    ui.explain_failure(PipelineError("featureCounts failed", stage="featurecounts_completed", sample=None,
                                     cause="disk full", remedy="free space"))
    out = capsys.readouterr().out
    for field in ("Problem", "Likely cause", "Recommended action", "Impact", "Retry"):
        assert field in out, field
    assert "not used" in out and "earlier" in out            # what is kept / discarded
    ui.explain_failure(PipelineError("bad config", impact="nothing was changed", retry="after editing the file"))
    out = capsys.readouterr().out
    assert "nothing was changed" in out and "after editing the file" in out


def test_failure_screen_names_the_step_the_user_sees(capsys):
    from rnaseq_pipeline import ui, workflow
    for tag, step in (("reference", "STEP 6: REFERENCE PREPARATION"), ("featurecounts_completed", "STEP 11:"),
                      ("count_matrix", "STEP 12:"), ("deseq2", "STEP 14:")):
        ui.explain_failure(PipelineError("x", stage=tag))
        assert step in capsys.readouterr().out, tag
    assert len({ui.STAGE_TITLES[s.key] for s in workflow.STAGES}) == len(workflow.STAGES)


# ---------------------------------------------------------------- P1/M4: aligner shown with its real status
def test_only_validated_aligner_accepted():
    from rnaseq_pipeline import config as C
    cfg = C.load()
    assert cfg["aligner"] == "hisat2" and not C.validate(cfg)
    cfg["aligner"] = "star"
    errs = C.validate(cfg)
    assert any("STAR" in e and "not available" in e for e in errs), errs


# ---------------------------------------------------------------- P2 finding H12: strand '?' in NCBI annotations
_GTF_OK = ('c1\tRefSeq\texon\t100\t200\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
           'c1\tRefSeq\texon\t300\t400\t.\t-\t.\tgene_id "g2"; transcript_id "t2";\n')


def test_unknown_strand_on_trans_spliced_transcript_is_noted(tmp_path):
    """NCBI marks transcript-level records of trans-spliced organellar genes (e.g. Arabidopsis nad1, nad2, rps12)
    with strand '?'; their exon records carry real strands and are what is counted."""
    f = tmp_path / "a.gtf"
    f.write_text(_GTF_OK + 'c1\tRefSeq\ttranscript\t100\t400\t.\t?\t.\tgene_id "g1"; transcript_id "t9"; '
                           'exception "trans-splicing";\n')
    info = reference_manager.validate_gtf(f)
    assert info["unknown_strand"] == {"transcript": ["g1"]}
    assert info["genes"] == 2


@pytest.mark.parametrize("ftype", ["exon", "CDS"])
def test_unknown_strand_on_counted_features_is_refused(tmp_path, ftype):
    f = tmp_path / "a.gtf"
    f.write_text(_GTF_OK + f'c1\tRefSeq\t{ftype}\t500\t600\t.\t?\t.\tgene_id "g3"; transcript_id "t3";\n')
    with pytest.raises(PipelineError) as e:
        reference_manager.validate_gtf(f)
    assert "strand" in str(e.value) and e.value.cause and e.value.remedy


def test_health_check_fastqc_job_uses_the_qc_step_options(tmp_path, monkeypatch):
    """FastQC 0.13 dropped --noextract (and -o): the health check must exercise the QC step's own options, so an
    incompatible FastQC fails in `--check` instead of mid-run."""
    from rnaseq_pipeline import doctor, qc_manager
    seen = []
    monkeypatch.setattr(qc_manager.runner, "run", lambda cmd, **kw: seen.append([str(c) for c in cmd]))
    fq = tmp_path / "s.fq"
    fq.write_text("@r\nACGT\n+\nIIII\n")
    qc_manager.run_fastqc([fq], tmp_path / "out", tmp_path, 2, tmp_path / "log", "test")
    qc_opts = {t for t in seen[0] if t.startswith("-")} - {"--threads", "--dir"}   # resources, not behaviour
    check_cmd = [str(c) for c in dict(doctor.FUNCTIONAL)["fastqc"](tmp_path)]
    assert qc_opts and qc_opts <= set(check_cmd), (qc_opts, check_cmd)
