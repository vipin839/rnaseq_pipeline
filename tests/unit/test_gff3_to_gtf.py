"""GFF3 -> GTF conversion for catalogue annotations published only as GFF3 (e.g. Gramene maize lines)."""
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
    assert stats == {"genes": 2, "transcripts": 2, "exons": 5, "orphan_exons": 1}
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
