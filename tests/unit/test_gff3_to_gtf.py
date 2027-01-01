"""GFF3 -> GTF conversion for catalogue annotations published only as GFF3 (e.g. Gramene maize lines)."""
import re

import pytest
import yaml

from rnaseq_pipeline import PipelineError, config
from rnaseq_pipeline import reference_manager as rm

GFF3 = """##gff-version 3
1\tensembl\tchromosome\t1\t5000\t.\t.\t.\tID=1;Name=chromosome:1
1\tensembl\texon\t100\t200\t.\t-\t.\tParent=Zm1_T002;Name=exon.1
1\tensembl\texon\t100\t250\t.\t-\t.\tParent=transcript:Zm1_T001,Zm1_T002
1\tensembl\tgene\t100\t900\t.\t-\t.\tID=Zm1;Name=Zm1;biotype=protein_coding
1\tensembl\tmRNA\t100\t900\t.\t-\t.\tID=Zm1_T001;Parent=Zm1;biotype=protein_coding
1\tensembl\tmRNA\t100\t900\t.\t-\t.\tID=Zm1_T002;Parent=Zm1;biotype=protein_coding
1\tensembl\texon\t800\t900\t.\t-\t.\tParent=transcript:Zm1_T001
1\tensembl\tCDS\t150\t200\t.\t-\t0\tParent=transcript:Zm1_T001
2\tensembl\tncRNA_gene\t10\t60\t.\t+\t.\tID=gene:RNA7;Name=miR%3B7a;biotype=miRNA
2\tensembl\texon\t10\t60\t.\t+\t.\tParent=gene:RNA7
2\tensembl\texon\t70\t80\t.\t+\t.\tParent=missing_T9
"""


def test_conversion(tmp_path):
    src, dest = tmp_path / "a.gff3", tmp_path / "a.gtf"
    src.write_text(GFF3)
    stats = rm.gff3_to_gtf(src, dest)
    assert stats == {"genes": 2, "transcripts": 2, "exons": 5, "orphan_exons": 1, "transcripts_without_gene": 0,
                     "transcripts_with_exons_from_cds": 0, "genes_without_exons": 0}
    rows = [l.split("\t") for l in dest.read_text().splitlines() if not l.startswith("#")]
    assert [r[0] for r in rows] == sorted((r[0] for r in rows), key=lambda c: {"1": 0, "2": 1}[c])
    exons = [r for r in rows if r[2] == "exon"]
    assert sum('transcript_id "Zm1_T002"' in r[8] for r in exons) == 2          # shared exon for both transcripts
    assert all('gene_id "Zm1"' in r[8] and 'gene_biotype "protein_coding"' in r[8] for r in exons[:4])
    mirna = [r for r in rows if 'gene_id "RNA7"' in r[8]]
    assert any(r[2] == "exon" and 'transcript_id "RNA7.t1"' in r[8] for r in mirna)
    assert 'gene_name "miR;7a"' in mirna[0][8]                                   # %3B decoded, prefix stripped
    assert not any("CDS" == r[2] for r in rows)
    info = rm.validate_gtf(dest)                       # the engine's own GTF checks accept the result
    assert info["genes"] == 2


def test_name_equal_to_id_is_not_repeated(tmp_path):
    src, dest = tmp_path / "b.gff3", tmp_path / "b.gtf"
    src.write_text(GFF3)
    rm.gff3_to_gtf(src, dest)
    gene_line = next(l for l in dest.read_text().splitlines() if '\tgene\t' in l and 'Zm1' in l)
    assert "gene_name" not in gene_line


def convert(tmp_path, *rows):
    """rows: (type, start, end, strand, attributes[, sequence])"""
    src, dest = tmp_path / "c.gff3", tmp_path / "c.gtf"
    src.write_text("##gff-version 3\n" + "".join(
        "\t".join([r[5] if len(r) > 5 else "1", "x", r[0], str(r[1]), str(r[2]), ".", r[3], ".", r[4]]) + "\n" for r in rows))
    stats = rm.gff3_to_gtf(src, dest)
    out = [x.split("\t") for x in dest.read_text().splitlines()[1:]]
    return stats, [(r[2], int(r[3]), int(r[4]), r[6], *re.findall(r'(?:gene|transcript)_id "([^"]*)"', r[8])) for r in out]


def test_nested_transcripts_belong_to_the_gene_above(tmp_path):
    stats, rows = convert(tmp_path, ("gene", 1, 90, "+", "ID=g"), ("primary_transcript", 1, 90, "+", "ID=p;Parent=g"),
                          ("exon", 1, 90, "+", "Parent=p"), ("miRNA", 10, 30, "+", "ID=m;Parent=p"),
                          ("exon", 10, 30, "+", "Parent=m"))
    assert stats["orphan_exons"] == 0 and ("exon", 10, 30, "+", "g", "m") in rows and ("exon", 1, 90, "+", "g", "p") in rows


def test_escaped_names(tmp_path):
    stats, rows = convert(tmp_path, ("gene", 1, 90, "-", "ID=g%2C1;Name=a%3Db"), ("mRNA", 1, 90, "-", "ID=t%2C1;Parent=g%2C1"),
                          ("exon", 1, 90, "-", "Parent=t%2C1"))
    assert ("exon", 1, 90, "-", "g,1", "t,1") in rows and stats["orphan_exons"] == 0
    assert 'gene_name "a=b"' in (tmp_path / "c.gtf").read_text()


def test_only_cds(tmp_path):
    stats, rows = convert(tmp_path, ("gene", 1, 500, "-", "ID=g"), ("mRNA", 1, 500, "-", "ID=t;Parent=g"),
                          ("CDS", 50, 100, "-", "ID=t;Parent=t"), ("five_prime_UTR", 101, 120, "-", "Parent=t"),
                          ("CDS", 300, 400, "-", "ID=t;Parent=t"), ("gene", 600, 700, "+", "ID=h"),
                          ("CDS", 600, 700, "+", "ID=cds1;Parent=h"), ("gene", 800, 900, "+", "ID=i"))
    assert [r for r in rows if r[0] == "exon"] == [("exon", 50, 120, "-", "g", "t"), ("exon", 300, 400, "-", "g", "t"),
                                                   ("exon", 600, 700, "+", "h", "h.t1")]
    assert stats["transcripts_with_exons_from_cds"] == 2 and stats["genes_without_exons"] == 1


def test_missing_parents_are_counted(tmp_path):
    stats, rows = convert(tmp_path, ("gene", 1, 9, "+", "ID=g"), ("exon", 1, 9, "+", "Parent=g"),
                          ("mRNA", 1, 9, "+", "ID=t;Parent=gone"), ("exon", 1, 9, "+", "Parent=t"), ("exon", 1, 9, "+", "Name=x"))
    assert stats["orphan_exons"] == 2 and stats["transcripts_without_gene"] == 1 and stats["exons"] == 1


@pytest.mark.parametrize("rows,why", [
    ([("gene", 1, 9, "+", "ID=g"), ("exon", 9, 1, "+", "Parent=g")], "line 3: impossible position 9-1"),
    ([("gene", 0, 9, "+", "ID=g")], "impossible position 0-9"), ([("gene", "x", 9, "+", "ID=g")], "impossible position"),
    ([("gene", 1, 9, "+", "ID=g"), ("exon", 1, 9, "-", "Parent=g")], "exon on 1 \\(-\\) belongs to g on 1"),
    ([("gene", 1, 9, "+", "ID=g"), ("exon", 1, 9, "+", "Parent=g", "2")], "belongs to g on 1"),
    ([("gene", 1, 9, "+", "ID=g"), ("gene", 1, 9, "+", "ID=g", "2")], "gene g is also on 1"),
    ([("gene", 1, 9, "+", "ID=g"), ("gene", 1, 9, "+", "ID=h"), ("mRNA", 1, 9, "+", "ID=t;Parent=g,h")], "several genes")])
def test_contradictions_stop_the_conversion(tmp_path, rows, why):
    with pytest.raises(PipelineError, match=why):
        convert(tmp_path, *rows)
    assert not (tmp_path / "c.gtf").exists()


def test_transcripts_in_a_circle_do_not_hang(tmp_path):
    stats, _ = convert(tmp_path, ("gene", 1, 9, "+", "ID=g"), ("mRNA", 1, 9, "+", "ID=a;Parent=b"), ("mRNA", 1, 9, "+", "ID=b;Parent=a"),
                       ("exon", 1, 9, "+", "Parent=a"))
    assert stats["orphan_exons"] == 1


@pytest.mark.parametrize("key", list(config.load_catalog()["packages"]))
def test_catalogue_record(key):
    """Every package offline: complete, internally consistent, and its checksum source is stated or stated as missing."""
    cat = config.load_catalog()
    p = cat["packages"][key]
    assert p["organism"] in cat["organisms"] and p["assembly"] and p["annotation_release"] and p["genome_size_bp"] > 1e7
    squash = re.compile(r"[^a-z0-9]")
    for part in ("genome", "annotation"):
        url = p[part]["url"]
        assert url.startswith("https://") and url.endswith(".gz") and 0 < p[part]["approx_size_gb"] < 5
        if p["source"] in ("ensembl", "ensembl_plants", "gramene"):
            assert squash.sub("", p["assembly"].lower()) in squash.sub("", url.rsplit("/", 1)[1].lower())
        if p["source"] == "ensembl_plants":
            release = p["annotation_release"].split()[-1]
            assert f"/release-{release}/" in url and p[part]["checksum_url"] == url.rsplit("/", 1)[0] + "/CHECKSUMS"
    is_gff = ".gff3" in p["annotation"]["url"]
    assert (p["annotation"].get("format") == "gff3") == is_gff
    assert p["checksum"]["type"] in ("md5", "bsd_sum") or (p["source"] == "gramene" and p["checksum"]["type"] == "none")


def test_catalogue_text_is_plain_yaml():
    text = config.CATALOG.read_text(encoding="utf-8")
    keys = re.findall(r"^  ([a-z0-9_A-Z]+):$", re.split(r"\n(?=\S)", text.split("\npackages:", 1)[1])[0], re.M)
    assert len(keys) == len(set(keys)) == len(yaml.safe_load(text)["packages"])         # a repeated key would hide a record
