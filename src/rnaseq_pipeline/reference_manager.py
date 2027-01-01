"""Reference database manager: selection, download, validation, compatibility checks, HISAT2 index."""
import fcntl
import gzip
import hashlib
import json
import os
import re
import shutil
import signal
import subprocess
import time
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path

from urllib.parse import unquote

from . import PipelineError, UserAbort, dependency_manager, net, runner, ui
from . import config as C
from .evidence import digest, write_json

IUPAC = b"ACGTNacgtnRYKMSWBDHVrykmswbdhv-*"
GTF_STRANDS = {"+", "-", "."}


# ------------------------------ checksums ------------------------------

def bsd_sum(path):
    """BSD 16-bit checksum as printed by `sum` (used in Ensembl CHECKSUMS)."""
    s = 0
    size = 0
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            size += len(chunk)
            for b in chunk:
                s = ((s >> 1) + ((s & 1) << 15) + b) & 0xFFFF
    return s, (size + 1023) // 1024


def bsd_sum_fast(path):
    """Same as bsd_sum but uses the coreutils `sum` binary when available (much faster)."""
    exe = shutil.which("sum")
    if exe:
        out = runner.tool_output([exe, str(path)], timeout=3600)
        if out:
            parts = out.split()
            return int(parts[0]), int(parts[1])
    return bsd_sum(path)


def expected_checksum(pkg, part, filename):
    """Return ('md5', hex) or ('bsd_sum', (sum, blocks)) or None."""
    ck = pkg.get("checksum", {})
    url = pkg[part].get("checksum_url") or ck.get("url")
    if not url:
        return None
    try:
        text = net.get_text(url)
    except PipelineError:
        ui.warn(f"could not fetch checksum list {url}; file integrity will rely on gzip test only")
        return None
    for line in text.splitlines():
        parts = line.split()
        if not parts:
            continue
        name = parts[-1].lstrip("./")
        if name.endswith(filename):
            if ck.get("type") == "bsd_sum" and len(parts) >= 3:
                return ("bsd_sum", (int(parts[0]), int(parts[1])))
            if ck.get("type") == "md5":
                return ("md5", parts[0])
    return None


def verify_checksum(path, expected):
    if expected is None:
        return None
    kind, val = expected
    got = net.md5(path) if kind == "md5" else bsd_sum_fast(path)
    if kind == "bsd_sum":
        return got[0] == val[0]
    return got == val


# ------------------------------ validation ------------------------------

NO_BASE = b"NRYKMSWBDHVX-*. "


def validate_fasta(path, fai_path=None):
    """Stream FASTA; return {names: [..], lengths: {..}, total_bp}. Raises PipelineError on format problems."""
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        raise PipelineError(f"genome FASTA missing or empty: {path}", stage="reference")
    names, lengths, seen, indexed = [], {}, set(), []
    cur, n = None, 0
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rb") as f:
        for lineno, line in enumerate(f, 1):
            line = line.rstrip(b"\r\n")
            if line.startswith(b">"):
                if cur is not None:
                    lengths[cur] = n
                name = line[1:].split(None, 1)[0].decode(errors="replace") if len(line) > 1 else ""
                if not name:
                    raise PipelineError(f"FASTA header without a name at line {lineno}", stage="reference")
                if name in seen:
                    raise PipelineError(f"duplicate sequence name in FASTA: {name}", stage="reference")
                seen.add(name)
                names.append(name)
                cur, n, known = name, 0, False
            else:
                if cur is None:
                    if line.strip():
                        raise PipelineError("FASTA does not start with a '>' header", stage="reference",
                                            cause=f"{path} may not be a FASTA file")
                    continue
                bad = line.translate(None, IUPAC)
                if bad:
                    raise PipelineError(f"invalid characters in FASTA sequence at line {lineno}",
                                        stage="reference", cause=repr(bytes(sorted(set(bad))[:5])))
                n += len(line)
                if not known and line.upper().strip(NO_BASE):
                    known = True
                    indexed.append(cur)
    if cur is not None:
        lengths[cur] = n
    if not names:
        raise PipelineError("FASTA contains no sequences", stage="reference")
    zero = [k for k, v in lengths.items() if v == 0]
    if zero:
        raise PipelineError(f"FASTA has empty sequences: {zero[:5]}", stage="reference")
    return {"names": names, "lengths": lengths, "total_bp": sum(lengths.values()), "n_sequences": len(names),
            "indexed": indexed}      # sequences with at least one A, C, G or T; HISAT2 leaves out the others


ATTR_RE = re.compile(r'(\S+)\s+"([^"]*)"')


def validate_gtf(path, attribute="gene_id", feature_type="exon"):
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        raise PipelineError(f"annotation GTF missing or empty: {path}", stage="reference")
    opener = gzip.open if path.name.endswith(".gz") else open
    seq_max_end, genes, transcripts = {}, set(), set()
    exons, features, header = 0, {}, []
    unknown_strand = {}          # feature type -> gene ids with strand '?' (allowed only on non-counted types)
    strand_needed = {"exon", "CDS", feature_type}
    missing_attr = 0
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        for lineno, line in enumerate(f, 1):
            if line.startswith("#"):
                if len(header) < 20:
                    header.append(line.strip())
                continue
            if not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 9:
                raise PipelineError(f"GTF line {lineno} has {len(cols)} columns (expected 9)", stage="reference",
                                    cause="file is not GTF (GFF3 uses key=value attributes and is not supported "
                                          "directly — convert with gffread -T)")
            seq, _, ftype, start, end, _, strand, _, attrs = cols
            try:
                s, e = int(start), int(end)
            except ValueError:
                raise PipelineError(f"GTF line {lineno}: non-integer coordinates", stage="reference") from None
            if s < 1 or e < s:
                raise PipelineError(f"GTF line {lineno}: invalid interval {s}-{e}", stage="reference")
            if strand == "?" and ftype not in strand_needed:
                # e.g. NCBI transcript records of trans-spliced organellar genes (Arabidopsis nad1/nad2/rps12):
                # pieces lie on both strands; their exon records carry real strands and are what is counted
                gid = dict(ATTR_RE.findall(attrs)).get(attribute, "?")
                unknown_strand.setdefault(ftype, [])
                if gid not in unknown_strand[ftype]:
                    unknown_strand[ftype].append(gid)
            elif strand not in GTF_STRANDS:
                raise PipelineError(f"GTF line {lineno}: invalid strand {strand!r} on a '{ftype}' record",
                                    stage="reference",
                                    cause="strand must be '+', '-' or '.'; reads are counted strand-specifically on "
                                          f"'{ftype}' records, so an unknown strand there cannot be used",
                                    remedy="use the provider's standard GTF for this assembly (or fix/remove these "
                                           "records); a GFF3 file can be converted with: gffread in.gff3 -T -o out.gtf")
            if "=" in attrs and '"' not in attrs:
                raise PipelineError("annotation looks like GFF3, not GTF", stage="reference",
                                    remedy="convert with: gffread annotation.gff3 -T -o annotation.gtf")
            features[ftype] = features.get(ftype, 0) + 1
            if e > seq_max_end.get(seq, 0):
                seq_max_end[seq] = e
            if ftype == feature_type:
                exons += 1
                a = dict(ATTR_RE.findall(attrs))
                if attribute not in a:
                    missing_attr += 1
                    continue
                genes.add(a[attribute])
                if "transcript_id" in a:
                    transcripts.add(a["transcript_id"])
    if exons == 0:
        raise PipelineError(f"GTF contains no '{feature_type}' features", stage="reference",
                            cause="featureCounts counts this feature type "
                                  "(bacterial NCBI GTFs annotate genes as CDS, not exon)",
                            remedy=f"set featurecounts_parameters.feature_type to a type present in the GTF "
                                   f"(found: {', '.join(sorted(features)) or 'none'})")
    if missing_attr > exons * 0.01:
        raise PipelineError(f"{missing_attr} {feature_type} lines lack {attribute}/transcript_id", stage="reference",
                            remedy="choose a standard GTF (GENCODE/Ensembl/UCSC)")
    build = None
    for h in header:
        m = re.search(r"(GRC[hm]\d+|hg\d+|mm\d+|R64[-\d]*)", h)
        if m and ("genome-build" in h or "description" in h or "assembly" in h.lower()):
            build = m.group(1)
            break
    return {"seqnames": sorted(seq_max_end), "seq_max_end": seq_max_end, "genes": len(genes),
            "transcripts": len(transcripts), "exons": exons, "feature_types": features,
            "header_build": build, "attribute": attribute, "feature_type": feature_type,
            "unknown_strand": unknown_strand}


def stringtie_annotation(gtf, out):
    """(path, removed): an annotation StringTie2 can parse.

    StringTie2 refuses two standard NCBI GTF conventions: gene-level records with transcript_id "" ("no valid ID
    found") and records with strand '?' (trans-spliced transcripts; only allowed on non-counted feature types, see
    validate_gtf). When present, a copy without exactly those records is written (exon/transcript structure
    unchanged); otherwise the original is used and nothing is written."""
    gtf, out = Path(gtf), Path(out)
    removed = {"gene records with an empty transcript_id": 0, "records with strand '?'": 0}
    tmp = out.with_name(out.name + ".partial")
    with open(gtf, encoding="utf-8", errors="replace") as f, open(tmp, "w") as o:
        for line in f:
            cols = line.split("\t")
            if len(cols) == 9 and cols[6] == "?":
                removed["records with strand '?'"] += 1
                continue
            if len(cols) == 9 and 'transcript_id ""' in cols[8]:
                removed["gene records with an empty transcript_id"] += 1
                continue
            o.write(line)
    if not any(removed.values()):
        tmp.unlink()
        return gtf, {}
    _install(tmp, out)
    return out, removed


def check_compatibility(fa, gtf, genome_assembly=None, annotation_assembly=None):
    """Return (errors, warnings)."""
    errors, warns = [], []
    fa_names = set(fa["names"])
    gtf_names = set(gtf["seqnames"])
    shared = fa_names & gtf_names
    if not shared:
        hint = ""
        if any(n.startswith("chr") for n in fa_names) != any(n.startswith("chr") for n in gtf_names):
            hint = " (one file uses 'chr1' style names and the other '1' style — different providers)"
        errors.append("no chromosome names are shared between genome FASTA and GTF" + hint)
    else:
        missing = gtf_names - fa_names
        if missing:
            frac = len(missing) / len(gtf_names)
            msg = f"{len(missing)} GTF sequence(s) not in FASTA (e.g. {sorted(missing)[:3]})"
            (errors if frac > 0.05 else warns).append(msg)
        over = [s for s in shared if gtf["seq_max_end"][s] > fa["lengths"][s]]
        if over:
            errors.append(f"annotation coordinates exceed chromosome length on {len(over)} sequence(s) "
                          f"(e.g. {over[0]}: GTF end {gtf['seq_max_end'][over[0]]:,} > length "
                          f"{fa['lengths'][over[0]]:,}) — genome and annotation are from DIFFERENT assemblies")
    if genome_assembly and annotation_assembly and _norm(genome_assembly) != _norm(annotation_assembly):
        errors.append(f"declared assemblies differ: genome {genome_assembly} vs annotation {annotation_assembly}")
    hb = gtf.get("header_build")
    if hb and genome_assembly and _norm(hb) != _norm(genome_assembly):
        errors.append(f"GTF header says build {hb}, but genome assembly is {genome_assembly}")
    return errors, warns


def _norm(a):
    a = str(a).lower().replace(" ", "")
    aliases = {"hg38": "grch38", "hg19": "grch37", "mm39": "grcm39", "mm10": "grcm38"}
    a = re.sub(r"\.p\d+$", "", a)
    return aliases.get(a, a)


# ------------------------------ store / paths ------------------------------

class RefPaths:
    def __init__(self, base):
        self.base = Path(base)
        self.genome = self.base / "genome" / "genome.fa"
        self.gtf = self.base / "annotation" / "annotation.gtf"
        self.transcripts = self.base / "transcriptome" / "transcripts.fa.gz"
        self.splice_sites = self.base / "annotation" / "splice_sites.txt"
        self.exons = self.base / "annotation" / "exons.txt"
        self.bed12 = self.base / "annotation" / "annotation.bed12"
        self.index_dir = self.base / "index"
        self.index_prefix = self.index_dir / "genome"
        self.checksums = self.base / "checksums"
        self.logs = self.base / "logs"
        self.manifest = self.base / "reference_manifest.yaml"


def store_dir(cfg, ref):
    root = Path(os.path.expanduser(cfg.get("reference_store", "~/rnaseq_references")))
    return root / ref["id"]


def custom_id(fasta, gtf):
    """Name of a custom reference in the store, from the contents of its files (never from names or paths)."""
    return "custom_" + hashlib.sha256((digest(fasta) + digest(gtf)).encode()).hexdigest()[:24]


@contextmanager
def store_lock(base):
    """One process at a time may change a reference in the shared store; others wait."""
    base = Path(base)
    base.parent.mkdir(parents=True, exist_ok=True)
    with open(base.parent / f".{base.name}.lock", "a+", encoding="utf-8") as fh:
        told = False
        while True:
            try:
                fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except BlockingIOError:
                if not told:
                    ui.info(f"another pipeline process is preparing {base.name}; waiting for it to finish")
                    told = True
                time.sleep(1)
        yield


def packages_for(catalog, organism):
    return {k: v for k, v in catalog["packages"].items() if v["organism"] == organism}


def describe(ref):
    return f"{ref.get('organism')} / {ref.get('assembly')} / {ref.get('annotation_release')} ({ref.get('source')})"


# ------------------------------ acquisition ------------------------------

def _gunzip_to(src, dest, log_file):
    tmp = dest.with_name(dest.name + ".part")
    dest.parent.mkdir(parents=True, exist_ok=True)
    runner.run(["gzip", "-dc", src], stage="reference", stdout_file=tmp, log_file=log_file,
               description=f"Decompressing {Path(src).name}")
    if not runner.DRY_RUN:
        os.replace(tmp, dest)


GFF_GENE_TYPES = {"gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"}
GFF_PREFIXES = ("gene:", "transcript:", "rna:", "mrna:", "mRNA:")


def _gff_attrs(text):
    """Attributes as written; a list is split at its commas before the escapes (%2C is part of a name) are decoded."""
    out = {}
    for part in text.strip().strip(";").split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def _gff_id(value):
    for p in GFF_PREFIXES:
        if value.startswith(p):
            return value[len(p):]
    return value


def _gtf_attr(**kv):
    return " ".join(f'{k} "{str(v).replace(chr(34), chr(39))}";' for k, v in kv.items() if v)


GFF_PARTS = {"CDS", "five_prime_UTR", "three_prime_UTR", "UTR"}
GFF_NOT_TRANSCRIPTS = GFF_PARTS | {"exon", "intron", "start_codon", "stop_codon", "polypeptide", "protein"}


def gff3_to_gtf(src, dest):
    """Convert a GFF3 annotation to the GTF that HISAT2, StringTie and featureCounts read (gene, transcript and exon
    lines with gene_id, transcript_id, gene_name, gene_biotype). Two passes, because some providers (e.g. Gramene
    maize) list exons before their transcripts; output is sorted by sequence (in file order) and position.

    A transcript without exon lines gets its exons from its CDS and UTR lines (as gffread does). Contradictions
    (bad coordinates, one transcript in two genes, an exon on another sequence or strand than its transcript) stop
    the conversion. Returns counts of everything, also of what was left out."""
    genes, tx, seq_order = {}, {}, {}

    def stop(n, why):
        raise PipelineError(f"the GFF3 annotation is contradictory in line {n}: {why}", stage="reference",
                            remedy="nothing was converted; use another annotation, or report this file to its provider")

    def lines():
        with open(src, encoding="utf-8", errors="replace") as fh:
            for n, line in enumerate(fh, 1):
                if line.startswith("##FASTA"):
                    return
                if line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\r\n").split("\t")
                if len(f) != 9:
                    stop(n, f"{len(f)} columns instead of 9")
                if not (f[3].isdigit() and f[4].isdigit() and 1 <= int(f[3]) <= int(f[4])):
                    stop(n, f"impossible position {f[3]}-{f[4]}")
                f[6] = f[6] if f[6] in "+-" else "."
                yield n, f, _gff_attrs(f[8])

    def parents(a):
        return [_gff_id(unquote(x.strip())) for x in a.get("Parent", "").split(",") if x.strip()]

    for n, f, a in lines():
        seq_order.setdefault(f[0], len(seq_order))
        if "ID" not in a or f[2] in GFF_NOT_TRANSCRIPTS:
            continue
        fid = _gff_id(unquote(a["ID"]))
        if f[2] in GFF_GENE_TYPES:
            old = genes.get(fid)
            if old:                                    # one gene in several lines: allowed if they belong together
                if (old["f"][0], old["f"][6]) != (f[0], f[6]):
                    stop(n, f"gene {fid} is also on {old['f'][0]} ({old['f'][6]})")
                old["f"][3], old["f"][4] = (str(x) for x in (min(int(old["f"][3]), int(f[3])),
                                                             max(int(old["f"][4]), int(f[4]))))
                continue
            genes[fid] = {"f": f, "name": unquote(a.get("Name") or a.get("gene_name") or ""),
                          "biotype": unquote(a.get("biotype") or a.get("gene_biotype") or a.get("gene_type") or "")}
        elif "Parent" in a:
            t = tx.setdefault(fid, {"f": f, "parents": [], "n": n})
            if (t["f"][0], t["f"][6]) != (f[0], f[6]):
                stop(n, f"transcript {fid} is also on {t['f'][0]} ({t['f'][6]})")
            t["parents"] += parents(a)

    def roots(pid, seen=()):
        """Genes above a feature; transcripts can be nested (miRNA in a primary transcript in a gene)."""
        if pid in tx and pid not in seen:
            return set().union(*(roots(x, (*seen, pid)) for x in tx[pid]["parents"])) if tx[pid]["parents"] else set()
        return {pid} if pid in genes else set()

    for tid, t in tx.items():
        found = roots(tid)
        if len(found) > 1:
            stop(t["n"], f"transcript {tid} belongs to several genes ({', '.join(sorted(found)[:3])})")
        t["gene"] = found.pop() if found else None
    recs, n_ex, orphans, has_exon, parts = [], 0, 0, set(), {}

    def attrs_for(gene_id, tid=None):
        g = genes.get(gene_id, {})
        name = g.get("name", "")
        return _gtf_attr(gene_id=gene_id, transcript_id=tid, gene_name=name if name and name != gene_id else "",
                         gene_biotype=g.get("biotype", ""))

    def owner(pid, f, n):
        """(gene, transcript) a part belongs to, or None."""
        if pid in tx and tx[pid]["gene"] is not None:
            above, gid, tid = tx[pid]["f"], tx[pid]["gene"], pid
        elif pid in genes:                             # attached directly to a gene (single-transcript genes)
            above, gid, tid = genes[pid]["f"], pid, pid + ".t1"
        else:
            return None
        if (above[0], above[6]) != (f[0], f[6]):
            stop(n, f"{f[2]} on {f[0]} ({f[6]}) belongs to {pid} on {above[0]} ({above[6]})")
        return gid, tid

    for gid, g in genes.items():
        f = g["f"]
        recs.append((seq_order[f[0]], int(f[3]), 0, f[:2] + ["gene"] + f[3:8] + [attrs_for(gid)]))
    for tid, t in tx.items():
        if t["gene"] is not None:
            f = t["f"]
            recs.append((seq_order[f[0]], int(f[3]), 1, f[:2] + ["transcript"] + f[3:8] + [attrs_for(t["gene"], tid)]))
    for n, f, a in lines():
        if f[2] != "exon" and f[2] not in GFF_PARTS:
            continue
        for pid in parents(a) or [""]:
            own = owner(pid, f, n)
            if own is None:
                orphans += f[2] == "exon"
            elif f[2] == "exon":
                recs.append((seq_order[f[0]], int(f[3]), 2, f[:2] + ["exon"] + f[3:8] + [attrs_for(*own)]))
                has_exon.add(own)
                n_ex += 1
            else:
                parts.setdefault(own, []).append((int(f[3]), int(f[4]), f))
    from_cds = 0
    for own, found in parts.items():
        if own in has_exon:
            continue
        joined = []
        for x, y, f in sorted(found, key=lambda p: p[:2]):
            if joined and x <= joined[-1][1] + 1:      # CDS and UTR of one exon touch each other
                joined[-1][1] = max(joined[-1][1], y)
            else:
                joined.append([x, y, f])
        for x, y, f in joined:
            recs.append((seq_order[f[0]], x, 2, [f[0], f[1], "exon", str(x), str(y), ".", f[6], ".", attrs_for(*own)]))
            n_ex += 1
        has_exon.add(own)
        from_cds += 1
    recs.sort(key=lambda r: (r[0], r[1], r[2]))
    tmp = Path(str(dest) + ".part")
    with open(tmp, "w", encoding="utf-8") as out:
        out.write("#!converted from GFF3 by rnaseq-pipeline\n")
        for r in recs:
            out.write("\t".join(r[3]) + "\n")
    os.replace(tmp, dest)
    return {"genes": len(genes), "transcripts": sum(1 for t in tx.values() if t["gene"] is not None),
            "exons": n_ex, "orphan_exons": orphans, "transcripts_without_gene": sum(t["gene"] is None for t in tx.values()),
            "transcripts_with_exons_from_cds": from_cds, "genes_without_exons": len(genes) - len({g for g, _ in has_exon})}


def _content_record(paths, part):
    return paths.checksums / f"{part}.content.json"


def _unchanged(paths, part, dest):
    """True if the prepared file still has the content it was accepted with. References prepared by older versions
    have no such record of their own; their manifest holds a SHA-256."""
    try:
        recorded = json.loads(_content_record(paths, part).read_text(encoding="utf-8"))["sha256"]
    except (OSError, ValueError, KeyError):
        man = C.load_yaml(paths.manifest) if paths.manifest.exists() else {}
        recorded = (((man or {}).get("sha256") or {}).get(part) or {}).get("sha256")
    return bool(recorded) and dest.is_file() and digest(dest) == recorded


def _aside(path):
    """Move a file that no longer matches its record out of the way (never deleted)."""
    target = path.with_name(f"{path.name}.changed.{datetime.now():%Y%m%d%H%M%S}.{os.getpid()}")
    os.replace(path, target)
    ui.warn(f"{path.name} differs from the file this reference was prepared from; kept as {target.name}")


def acquire(ref, paths, log_file):
    """Download (catalog) or link (custom) genome + GTF into the store. A file already there is used only if its
    content is the recorded one."""
    if not runner.DRY_RUN:
        for d in (paths.genome.parent, paths.gtf.parent, paths.checksums, paths.logs, paths.transcripts.parent):
            d.mkdir(parents=True, exist_ok=True)
    record = {}
    if ref["kind"] == "catalog":
        pkg = ref["package"]
        for part, dest in (("genome", paths.genome), ("annotation", paths.gtf)):
            url = pkg[part]["url"]
            gz = paths.checksums.parent / "downloads" / Path(url).name
            record[part] = {"url": url, "path": str(dest)}
            if not runner.DRY_RUN and dest.exists():
                if _unchanged(paths, part, dest):
                    ui.skipped(f"{part}: already prepared, content verified ({dest})")
                    write_json(_content_record(paths, part), {"sha256": digest(dest), "url": url})
                    continue
                _aside(dest)
            exp = expected_checksum(pkg, part, Path(url).name)
            net.download(url, gz, stage="reference", log_file=log_file)
            if not runner.DRY_RUN:
                ok = verify_checksum(gz, exp)
                if ok is False:
                    bad = gz.with_name(gz.name + ".badchecksum")
                    os.replace(gz, bad)
                    raise PipelineError(f"{part} download failed checksum verification", stage="reference",
                                        cause=f"file kept as {bad}", remedy="re-run reference preparation")
                (paths.checksums / f"{part}.checksum.txt").write_text(
                    f"file: {gz.name}\nprovider_checksum: {exp}\nverified: {ok}\nsha256: {digest(gz)}\n")
                ui.ok(f"{part} checksum " + ("verified against provider" if ok else "not published; SHA-256 recorded"))
            record[part]["checksum"] = str(exp)
            if part == "annotation" and pkg[part].get("format") == "gff3":
                raw = dest.with_name("annotation.gff3")
                _gunzip_to(gz, raw, log_file)
                if runner.DRY_RUN:
                    continue
                stats = gff3_to_gtf(raw, dest)
                if not stats["exons"]:
                    dest.unlink()
                    raise PipelineError("the GFF3 annotation contains no usable exons", stage="reference",
                                        cause=f"{stats}", remedy="choose another annotation for this genome")
                ui.ok(f"annotation converted from GFF3: {stats['genes']} genes, {stats['transcripts']} transcripts, "
                      f"{stats['exons']} exons")
                left = [f"{stats[k]} {what}" for k, what in (
                    ("orphan_exons", "exon(s) without a known transcript were left out"),
                    ("transcripts_without_gene", "transcript(s) without a known gene were left out"),
                    ("transcripts_with_exons_from_cds", "transcript(s) had no exon lines; their CDS and UTR lines were used"),
                    ("genes_without_exons", "gene(s) have no exon and cannot be counted")) if stats[k]]
                if left:
                    ui.warn("annotation: " + "; ".join(left))
                record[part]["converted_from"] = "gff3"
                record[part]["conversion"] = stats
            else:
                _gunzip_to(gz, dest, log_file)
            if not runner.DRY_RUN:
                write_json(_content_record(paths, part), {"sha256": digest(dest), "url": url})
        if pkg.get("transcripts"):
            record["transcripts"] = {"url": pkg["transcripts"]["url"], "downloaded": False,
                                     "note": "optional; not required for HISAT2/featureCounts in v1"}
    else:
        for part, src, dest in (("genome", ref["fasta"], paths.genome), ("annotation", ref["gtf"], paths.gtf)):
            src = Path(src)
            record[part] = {"path": str(dest), "source_file": str(src)}
            if runner.DRY_RUN:
                continue
            if not src.exists():
                raise PipelineError(f"the {part} file is no longer there: {src}", stage="reference",
                                    remedy="restore it, or choose the reference again")
            recorded = _content_record(paths, part).exists() or paths.manifest.exists()
            if dest.exists() and os.path.samefile(src, dest):
                if recorded and not _unchanged(paths, part, dest):
                    raise PipelineError(f"the {part} of this prepared reference was changed after it was prepared: "
                                        f"{dest}", stage="reference",
                                        remedy="restore the original file, or choose the changed files as a new "
                                               "custom reference")
            elif not (dest.is_file() and not dest.is_symlink() and _unchanged(paths, part, dest)):
                if dest.is_symlink():
                    dest.unlink()
                elif dest.exists():
                    _aside(dest)
                if src.name.endswith(".gz"):
                    _gunzip_to(src, dest, log_file)
                else:
                    dest.symlink_to(src.resolve())
            write_json(_content_record(paths, part), {"sha256": digest(dest), "source_sha256": digest(src)})
    return record


# ------------------------------ preparation ------------------------------

def index_files(prefix):
    prefix = Path(prefix)
    small = [prefix.parent / f"{prefix.name}.{i}.ht2" for i in range(1, 9)]
    large = [prefix.parent / f"{prefix.name}.{i}.ht2l" for i in range(1, 9)]
    if all(p.exists() for p in small):
        return small
    if all(p.exists() for p in large):
        return large
    return None


def index_valid(prefix, fasta_names):
    """Quick structural check: all parts present and the sequence names are those of the genome. HISAT2 leaves out
    sequences without any A, C, G or T; fasta_names must not contain those."""
    files = index_files(prefix)
    if not files or any(f.stat().st_size == 0 for f in files):
        return False, "index files missing or empty"
    code, out = runner.tool_run(["hisat2-inspect", "-n", str(prefix)], timeout=600)
    if code != 0:
        return False, "hisat2-inspect failed"
    names = {l.split()[0] for l in out.splitlines() if l.strip() and not l.startswith("Warning:")}
    if fasta_names is not None and names != set(fasta_names):
        return False, f"index sequences ({len(names)}) differ from genome FASTA ({len(fasta_names)})"
    return True, f"{len(names)} sequences"


_ACGT = bytes(c if c in b"ACGT" else ord("N") for c in bytes(range(256)).upper())


def sequence_digests(stream):
    """{name: (length, SHA-256 of the sequence)} of a FASTA byte stream, as HISAT2 stores it: capital A, C, G, T,
    everything else N. Sequences of N only are left out (HISAT2 does not index them)."""
    out, name, h, n, known = {}, None, None, 0, False
    for line in stream:
        if line.startswith(b">"):
            if name is not None and known:
                out[name] = (n, h.hexdigest())
            name, h, n, known = line[1:].split()[0].decode(), hashlib.sha256(), 0, False
        elif name is not None:
            seq = line.strip().translate(_ACGT)
            h.update(seq)
            n += len(seq)
            known = known or seq.strip(b"N") != b""
    if name is not None and known:
        out[name] = (n, h.hexdigest())
    return out


def _splice_set(lines):
    out = set()
    for line in lines:
        c = line.rstrip("\n").split("\t")
        if len(c) == 4:
            out.add((c[0].split()[0], c[1], c[2], c[3]))
    return out


def inspect_index(prefix, genome, splice_sites):
    """Prove what an index of unknown origin was built from, by reading the sequence and splice sites back out of it.
    Returns (problem or None, splice sites in index: bool)."""
    proc = subprocess.Popen(["hisat2-inspect", str(prefix)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                            stdin=subprocess.DEVNULL, env=runner.child_env())
    try:
        indexed = sequence_digests(proc.stdout)
    finally:
        proc.stdout.close()
        code = proc.wait()
    if code != 0:
        return "hisat2-inspect cannot read the index", False
    with open(genome, "rb") as f:
        expected = sequence_digests(f)
    if indexed != expected:
        diff = sorted(k for k in indexed.keys() | expected.keys() if indexed.get(k) != expected.get(k))
        return f"the index was built from another genome sequence (differs in {len(diff)} sequence(s), e.g. " \
               f"{', '.join(diff[:3])})", False
    code, text = runner.tool_run(["hisat2-inspect", "--ss", str(prefix)], timeout=3600)
    inside = _splice_set((text or "").splitlines()) if code == 0 else set()
    if inside:
        with open(splice_sites, encoding="utf-8") as f:
            if inside != _splice_set(f):
                return "the splice sites in the index are not those of this annotation", True
    return None, bool(inside)


def _recipe(paths, use_ss, extra_args):
    return {"genome": digest(paths.genome), "splice_sites": digest(paths.splice_sites) if use_ss else None,
            "exons": digest(paths.exons) if use_ss else None, "extra_args": [str(x) for x in extra_args]}


def record_index(folder, recipe, provenance):
    files = index_files(folder / "genome")
    write_json(folder / "build.json", {"recipe": recipe, "provenance": provenance,
                                       "hisat2": dependency_manager.version_of("hisat2-build"),
                                       "files": {f.name: digest(f) for f in files}})


def index_problem(folder, paths, extra_args, use_ss):
    """Why the index in `folder` cannot serve this request, or None. use_ss None: either kind will do.
    A record is only ever written by a build here or after the contents were read back and compared."""
    files = index_files(folder / "genome")
    if not files:
        return "no complete index"
    try:
        built = json.loads((folder / "build.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        built = None
    if built is None:
        if extra_args:
            return "it is not known with which options it was built"
        ui.running(f"checking where the index {folder.name} comes from (reading its sequences back)")
        why, has_ss = inspect_index(folder / "genome", paths.genome, paths.splice_sites)
        if why:
            return why
        record_index(folder, _recipe(paths, has_ss, []), "sequences and splice sites read back and compared")
        built = json.loads((folder / "build.json").read_text(encoding="utf-8"))
    if {f.name: digest(f) for f in files} != built.get("files"):
        return "index files were changed after they were made"
    has_ss = built["recipe"]["splice_sites"] is not None
    if built["recipe"] != _recipe(paths, has_ss, extra_args):
        return "it was built from other sequences, splice sites or options"
    if use_ss is not None and has_ss != use_ss:
        return "splice sites are " + ("in" if has_ss else "not in") + " the index, the setting asks for the opposite"
    return None


BUILD_RETRY_SIGNALS = (signal.SIGSEGV, signal.SIGBUS, signal.SIGABRT)


def extract_splice_sites(paths, log_file):
    """Splice sites and exons of the present annotation (replaced only if they differ)."""
    for script, dest, what in (("hisat2_extract_splice_sites.py", paths.splice_sites, "known splice sites"),
                               ("hisat2_extract_exons.py", paths.exons, "exons")):
        tmp = dest.with_name(dest.name + ".part")
        runner.run([script, paths.gtf], stage="reference", stdout_file=tmp, log_file=log_file,
                   description=f"Extracting {what} from GTF")
        if not runner.DRY_RUN:
            _install(tmp, dest)


def _install(tmp, dest):
    """Move a finished file into the shared store, leaving an identical one untouched (other projects record it)."""
    if dest.is_file() and digest(tmp) == digest(dest):
        tmp.unlink()
    else:
        os.replace(tmp, dest)


def build_index(paths, fa_info, threads, mem_gb, use_ss, log_file, extra_args=()):
    """Build HISAT2 index into a temp dir, validate, then move into place. Returns whether splice sites are in it."""
    if not runner.DRY_RUN and not paths.splice_sites.exists():
        extract_splice_sites(paths, log_file)
    if not runner.DRY_RUN and paths.splice_sites.stat().st_size == 0:
        ui.warn("no splice sites in this annotation (normal for bacteria / single-exon genomes)")
        if use_ss:
            # hisat2-build aborts on an empty --ss file; a plain index is correct when there are no introns
            ui.info("building a plain HISAT2 index (no --ss/--exon)")
            use_ss = False
    tmp = paths.index_dir.with_name(paths.index_dir.name + ".building")
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    cmd = ["hisat2-build", "-p", str(threads)]
    if use_ss:
        cmd += ["--ss", paths.splice_sites, "--exon", paths.exons]
    cmd += [str(x) for x in extra_args]
    cmd += [paths.genome, tmp / "genome"]
    res = runner.run(cmd, stage="reference", log_file=log_file, check=False,
                     description="Building HISAT2 index (this can take a long time for large genomes)")
    if runner.DRY_RUN:
        return use_ss
    sig = runner.signal_of(res.returncode)
    if sig in BUILD_RETRY_SIGNALS and threads > 1:
        # hisat2-build 2.2.x occasionally crashes in its multithreaded phase (~0.6% of builds here; 0 of 395
        # single-threaded builds crashed) and the index it builds does not depend on the thread count, so one
        # single-threaded retry is safe. Out-of-memory kills and SIGILL are not retried: they would recur.
        ui.warn(f"hisat2-build crashed ({signal.Signals(sig).name}) — an intermittent crash in HISAT2's multithreaded "
                "index build, not a problem with your files. The partial index was discarded; retrying once with a "
                "single thread (slower; the index is identical)")
        shutil.rmtree(tmp)
        tmp.mkdir(parents=True)
        cmd[cmd.index("-p") + 1] = "1"
        res = runner.run(cmd, stage="reference", log_file=log_file, check=False,
                         description="Building HISAT2 index again (single thread)")
    if res.returncode != 0:
        meaning = runner.describe_exit(res.returncode)
        raise PipelineError(f"hisat2-build failed (exit code {res.returncode})" + (f" — {meaning}" if meaning else ""),
                            stage="reference", cause=(runner.tail_file(log_file) + f"\n  Full log: {log_file}") if log_file else None,
                            remedy=("run 'rnaseq-pipeline --check': it names a build of the program that runs on "
                                    "this CPU" if "SIGILL" in meaning else
                                    "free memory (see the RAM estimate above) or disk space, then resume; the "
                                    "partial index is never used"))
    ok, why = index_valid(tmp / "genome", fa_info.get("indexed", fa_info["names"]))
    if not ok:
        raise PipelineError(f"built HISAT2 index failed validation: {why}", stage="reference",
                            remedy=f"see {log_file}; check RAM/disk")
    record_index(tmp, _recipe(paths, use_ss, extra_args), "built by this pipeline")
    if paths.index_dir.exists():
        old = paths.index_dir.with_name(f"{paths.index_dir.name}.old.{datetime.now():%Y%m%d%H%M%S}")
        os.replace(paths.index_dir, old)
        ui.info(f"previous index moved aside to {old}")
    os.replace(tmp, paths.index_dir)
    return use_ss


def index_ram_needed_gb(genome_bp, use_ss):
    return genome_bp * (60 if use_ss else 2.8) / 1e9 + 0.5


def gtf_to_bed12(gtf, bed, feature_type="exon"):
    """Convert GTF features to BED12 (for RSeQC infer_experiment). For annotations without exons
    (bacteria) the counting feature (CDS) is used instead, keyed by gene."""
    tx = {}
    with open(gtf, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) != 9 or c[2] != feature_type:
                continue
            m = re.search(r'transcript_id "([^"]+)"', c[8]) or re.search(r'gene_id "([^"]+)"', c[8])
            if not m:
                continue
            t = tx.setdefault(m.group(1), [c[0], c[6], []])
            t[2].append((int(c[3]) - 1, int(c[4])))
    tmp = Path(str(bed) + ".part")
    with open(tmp, "w") as out:
        for tid, (chrom, strand, ex) in tx.items():
            ex.sort()
            start, end = ex[0][0], max(e for _, e in ex)
            sizes = ",".join(str(e - s) for s, e in ex)
            starts = ",".join(str(s - start) for s, _ in ex)
            out.write(f"{chrom}\t{start}\t{end}\t{tid}\t0\t{strand if strand in '+-' else '+'}\t{start}\t{end}"
                      f"\t0\t{len(ex)}\t{sizes},\t{starts},\n")
    _install(tmp, Path(bed))
    return len(tx)


def write_manifest(path, data):
    C.save_yaml(data, path)


def link_into_project(project, paths):
    """Symlink store files into <project>/reference so the project is self-describing (no copies)."""
    pairs = [(paths.genome, project.path("reference", "genome", "genome.fa")),
             (paths.gtf, project.path("reference", "annotation", "annotation.gtf")),
             (paths.splice_sites, project.path("reference", "annotation", "splice_sites.txt")),
             (paths.exons, project.path("reference", "annotation", "exons.txt")),
             (paths.bed12, project.path("reference", "annotation", "annotation.bed12"))]
    for f in index_files(paths.index_prefix) or []:
        pairs.append((f, project.path("reference", "index", f.name)))
    for src, dst in pairs:
        if not Path(src).exists():
            continue
        if dst.is_symlink() or dst.exists():
            if dst.resolve() == Path(src).resolve():
                continue
            if not dst.is_symlink():
                raise PipelineError(f"{dst} is a real file, not a link; refusing to replace it",
                                    remedy="move it aside manually if it is no longer needed")
            dst.unlink()
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.symlink_to(Path(src).resolve())


# ------------------------------ NCBI assembly search (any organism) ------------------------------

DATASETS_API = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome"
NCBI_FTP = "https://ftp.ncbi.nlm.nih.gov/genomes/all"


def ftp_dir(accession, assembly_name):
    """https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/013/265/GCF_000013265.1_ASM1326v1"""
    prefix, digits = accession.split("_", 1)
    num = digits.split(".")[0]
    parts = [num[i:i + 3] for i in range(0, 9, 3)]
    safe_name = re.sub(r"[^A-Za-z0-9._-]", "_", assembly_name)
    return f"{NCBI_FTP}/{prefix}/{parts[0]}/{parts[1]}/{parts[2]}/{accession}_{safe_name}"


def search_ncbi(query, limit=10, reference_only=True):
    """Search NCBI Datasets for assemblies of an organism (name or taxid). Returns display records."""
    import json as _json
    import urllib.parse
    q = urllib.parse.quote(str(query).strip())
    url = (f"{DATASETS_API}/taxon/{q}/dataset_report?page_size={limit}"
           f"&filters.assembly_version=current" + ("&filters.reference_only=true" if reference_only else ""))
    text = net.get_text(url)
    try:
        data = _json.loads(text)
    except ValueError:
        raise PipelineError(f"unexpected response from NCBI Datasets for {query!r}") from None
    out = []
    for r in data.get("reports", []):
        info = r.get("assembly_info", {})
        ann = r.get("annotation_info") or {}
        stats = r.get("assembly_stats", {}) or {}
        acc, name = r.get("accession", ""), info.get("assembly_name", "")
        if not acc or not name:
            continue
        out.append({
            "accession": acc, "assembly_name": name,
            "organism": r.get("organism", {}).get("organism_name", ""),
            "strain": (r.get("organism", {}).get("infraspecific_names") or {}).get("strain", ""),
            "level": info.get("assembly_level", ""), "annotation": ann.get("name", ""),
            "annotation_date": ann.get("release_date", ""),
            "genome_bp": int(stats.get("total_sequence_length") or 0),
            "refseq_category": info.get("refseq_category", ""),
            "ftp": ftp_dir(acc, name),
        })
    return out


def ncbi_package(rec):
    """Turn a search result into a catalog-style package (same shape as config/reference_catalog.yaml)."""
    ftp = rec.get("ftp") or ftp_dir(rec["accession"], rec["assembly_name"])
    base = f"{ftp}/{rec['accession']}_{re.sub(r'[^A-Za-z0-9._-]', '_', rec['assembly_name'])}"
    gb = max(0.001, rec["genome_bp"] / 1e9 * 0.3)  # gzipped FASTA is roughly 0.3 bytes per base
    return {
        "organism": rec["organism"], "source": "refseq" if rec["accession"].startswith("GCF") else "genbank",
        "assembly": rec["assembly_name"], "annotation_release": rec["annotation"] or rec["accession"],
        "genome": {"url": f"{base}_genomic.fna.gz", "approx_size_gb": round(gb, 3)},
        "annotation": {"url": f"{base}_genomic.gtf.gz", "approx_size_gb": round(gb * 0.06, 3)},
        "checksum": {"type": "md5", "url": f"{ftp}/md5checksums.txt"},
        "index_approx_size_gb": round(max(0.02, rec["genome_bp"] / 1e9 * 1.5), 2),
        "genome_size_bp": rec["genome_bp"],
    }


def annotation_available(rec):
    """HEAD the GTF: not every assembly has one."""
    pkg = ncbi_package(rec)
    out = runner.tool_output(["curl", "-sIL", "-o", "/dev/null", "-w", "%{http_code}", "--max-time", "25",
                              pkg["annotation"]["url"]], timeout=60)
    return (out or "").strip().endswith("200")


def feature_type_counts(path):
    """Fast scan of GTF column 3 -> {feature_type: count} (used to detect bacterial CDS-only annotation)."""
    opener = gzip.open if str(path).endswith(".gz") else open
    counts = {}
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.split("\t", 4)
            if len(cols) > 2:
                counts[cols[2]] = counts.get(cols[2], 0) + 1
    return counts


def suggest_feature_type(counts, configured):
    """Return (suggested_type, reason) when the configured type is clearly wrong for this annotation."""
    have = counts.get(configured, 0)
    genes = counts.get("gene", 0)
    # a usable counting feature occurs at least about once per gene (eukaryotes: many exons per gene)
    if have and (not genes or have >= 0.9 * genes):
        return None, None
    for alt in ("CDS", "exon", "transcript"):
        if alt != configured and counts.get(alt, 0) >= max(1, 0.5 * genes):
            return alt, (f"annotation has {have:,} '{configured}' but {counts[alt]:,} '{alt}' features "
                         f"for {genes:,} genes (typical of bacterial/NCBI annotation)")
    return None, None


# ------------------------------ full preparation (used with or without a project) ------------------------------

def prepare(ref, cfg, threads, mem_gb, ram_available_gb, log_file, on_feature_type=None, confirm_ram=None,
            dry_run=False):
    """Prepare a reference in the shared store, holding its lock (see _prepare for the arguments and result)."""
    ref = dict(ref)
    args = cfg, threads, mem_gb, ram_available_gb, log_file, on_feature_type, confirm_ram, dry_run
    if dry_run:
        return _prepare(ref, *args)
    source = {}
    if ref["kind"] == "custom":
        # The files the user chose are looked at again each time: if their content changed, this is another reference
        # with its own folder, and results of other projects keep the one they were made with.
        source = {"source_fasta": str(ref.get("source_fasta") or ref["fasta"]),
                  "source_gtf": str(ref.get("source_gtf") or ref["gtf"])}
        ref.update(fasta=source["source_fasta"], gtf=source["source_gtf"])
        for f in source.values():
            if not Path(f).is_file():
                raise PipelineError(f"the reference file is no longer there: {f}", stage="reference",
                                    remedy="restore it, or choose the reference again")
        ref["id"] = custom_id(ref["fasta"], ref["gtf"])
        ref["store"] = str(Path(ref["store"]).parent / ref["id"])
        source.update(id=ref["id"], store=ref["store"])
    with store_lock(ref["store"]):
        manifest, info = _prepare(ref, *args)
    if source and custom_id(ref["fasta"], ref["gtf"]) != ref["id"]:
        raise PipelineError("the reference files changed while they were being prepared", stage="reference",
                            remedy="wait until they are complete, then run this step again")
    info["state"].update(source)
    return manifest, info


def _prepare(ref, cfg, threads, mem_gb, ram_available_gb, log_file, on_feature_type=None, confirm_ram=None,
            dry_run=False):
    """Acquire, validate and index a reference in the shared store.

    on_feature_type(alt, why, counts) -> bool   asked when the annotation has no usable counting feature
    confirm_ram(need_gb, avail_gb)     -> bool   asked when the index build may not fit in memory
    Returns (manifest, info) where info carries what a project needs (index prefix, gtf, bed12, ...).
    """
    paths = RefPaths(ref["store"])
    record = acquire(ref, paths, log_file)
    if dry_run:
        build_index(paths, {"names": []}, threads, mem_gb, False, log_file)
        return None, None

    ui.running("Validating genome FASTA (streaming)")
    fa = validate_fasta(paths.genome)
    ui.ok(f"FASTA valid: {fa['n_sequences']} sequences, {fa['total_bp']:,} bp")

    ui.running("Validating GTF")
    ftype = cfg["featurecounts_parameters"]["feature_type"]
    counts = feature_type_counts(paths.gtf)
    alt, why = suggest_feature_type(counts, ftype)
    switched = False
    if alt:
        ui.warn(why)
        ui.info(f"counting '{ftype}' would miss most genes in this annotation")
        if on_feature_type is None or on_feature_type(alt, why, counts):
            ftype, switched = alt, True
    gtf = validate_gtf(paths.gtf, cfg["featurecounts_parameters"]["attribute"], ftype)
    ui.ok(f"GTF valid: {gtf['genes']:,} genes, {gtf['transcripts']:,} transcripts, {gtf['exons']:,} {ftype} features")
    st_gtf, st_removed = stringtie_annotation(paths.gtf, paths.gtf.with_name("annotation.stringtie.gtf"))
    if st_removed:
        ui.info("StringTie2 cannot parse " + " and ".join(f"{n:,} {k}" for k, n in st_removed.items() if n)
                + f" (standard in NCBI GTFs); it uses {st_gtf.name}, a copy without those records (exons unchanged)")
    for kind, ids in gtf["unknown_strand"].items():
        ui.warn(f"{len(ids)} '{kind}' record(s) have strand '?' (genes: {', '.join(ids[:8])}). This is how NCBI marks "
                "trans-spliced genes whose pieces lie on both strands (e.g. organellar nad1, nad2, rps12). Their "
                f"{ftype} records carry real strands and are counted normally; recorded in reference_manifest.yaml")
    if "exon" not in gtf["feature_types"]:
        ui.info("no 'exon' features (typical for bacterial annotation): HISAT2 will align without splice sites "
                "and StringTie2 transcript quantification is not meaningful")

    errors, warns = check_compatibility(fa, gtf, ref.get("assembly"), ref.get("annotation_assembly",
                                                                              ref.get("assembly")))
    for w in warns:
        ui.warn(w)
    if errors:
        for e in errors:
            ui.error(e)
        if not ref.get("override_compatibility"):
            raise PipelineError("genome and annotation are not compatible", stage="reference",
                                remedy="select a matching genome/annotation pair (same assembly and provider)")
        ui.warn("compatibility errors OVERRIDDEN by user (recorded in manifest)")
    ui.ok("genome/annotation compatibility checks passed")

    runner.run(["samtools", "faidx", paths.genome], stage="reference", log_file=log_file,
               description="Indexing FASTA")
    bed_feature = ftype if counts.get("exon", 0) < counts.get("gene", 0) * 0.9 else "exon"
    if bed_feature != "exon":     # another project may use the same annotation with its exons
        paths.bed12 = paths.bed12.with_name(f"annotation.{bed_feature}.bed12")
    n_tx = gtf_to_bed12(paths.gtf, paths.bed12, bed_feature)
    ui.ok(f"BED12 written for strandedness inference ({n_tx:,} {bed_feature} features)")

    setting = cfg["hisat2_build"]["use_splice_sites_in_index"]
    extra = [str(x) for x in cfg["hisat2_build"].get("extra_args", [])]
    extract_splice_sites(paths, log_file)
    no_introns = paths.splice_sites.stat().st_size == 0
    wanted = None if setting == "auto" else bool(setting) and not no_introns
    folders = [d for d in [paths.base / "index", *sorted(paths.base.glob("index-*"))]
               if not d.name.endswith((".building",)) and ".old." not in d.name]
    if ref.get("external_index"):
        paths.index_dir = paths.base / "index-imported"
        if not index_files(paths.index_dir / "genome"):
            paths.index_dir.mkdir(parents=True, exist_ok=True)
            for f in index_files(ref["external_index"]) or []:
                (paths.index_dir / f"genome{f.name[len(Path(ref['external_index']).name):]}").symlink_to(f.resolve())
        folders = [paths.index_dir, *[d for d in folders if d != paths.index_dir]]
        record["index"] = {"external_prefix": ref["external_index"]}
    chosen = None
    for d in folders:
        why = index_problem(d, paths, extra, wanted)
        if why is None:
            chosen = d
            break
        if index_files(d / "genome"):
            ui.info(f"existing index {d.name} is not used: {why}")
    if chosen:
        paths.index_dir = chosen
        built = json.loads((chosen / "build.json").read_text(encoding="utf-8"))
        use_ss = built["recipe"]["splice_sites"] is not None
        ui.skipped(f"existing HISAT2 index matches this genome, annotation and options ({chosen.name}); not rebuilding")
    else:
        use_ss = wanted if wanted is not None else (
            index_ram_needed_gb(fa["total_bp"], True) <= ram_available_gb * 0.9 and not no_introns)
        if any(index_files(d / "genome") for d in folders):
            # projects that used the existing index keep it; this request gets its own folder
            name = hashlib.sha256(json.dumps(_recipe(paths, use_ss, extra), sort_keys=True).encode()).hexdigest()[:12]
            paths.index_dir = paths.base / f"index-{name}"
        else:
            paths.index_dir = paths.base / "index"
        need = index_ram_needed_gb(fa["total_bp"], use_ss)
        ui.info(f"HISAT2 index build: splice sites in index = {use_ss} (est. RAM {need:.1f} GB; "
                f"available {ram_available_gb} GB)")
        if not use_ss:
            ui.info("known splice sites will be supplied at alignment time (--known-splicesite-infile)")
        if need > ram_available_gb:
            ui.warn("estimated RAM exceeds available memory; the build may fail or swap heavily")
            if confirm_ram is not None and not confirm_ram(need, ram_available_gb):
                raise UserAbort("index build cancelled")
        use_ss = build_index(paths, fa, threads, mem_gb, use_ss, log_file, extra)
        built = json.loads((paths.index_dir / "build.json").read_text(encoding="utf-8"))
        ui.ok("HISAT2 index built and validated")
    paths.index_prefix = paths.index_dir / "genome"

    checksums = {label: {"sha256": digest(f), "size": Path(f).stat().st_size, "mtime_ns": Path(f).stat().st_mtime_ns}
                 for label, f in (("genome", paths.genome), ("annotation", paths.gtf))}
    manifest = {
        "sha256": checksums,
        "organism": ref.get("organism"), "source": ref.get("source"), "genome_assembly": ref.get("assembly"),
        "annotation_assembly": ref.get("annotation_assembly", ref.get("assembly")),
        "annotation_release": ref.get("annotation_release"), "label": ref.get("label"), "files": record,
        "genome": {"path": str(paths.genome), "sequences": fa["n_sequences"], "total_bp": fa["total_bp"]},
        "annotation": {"path": str(paths.gtf), "genes": gtf["genes"], "transcripts": gtf["transcripts"],
                       "counted_features": gtf["exons"], "feature_type": ftype,
                       "feature_types": gtf["feature_types"], "header_build": gtf["header_build"]},
        "index": {"prefix": str(paths.index_prefix), "status": "valid", "splice_sites_in_index": use_ss,
                  "recipe": built["recipe"], "provenance": built["provenance"], "files": built["files"],
                  "splice_sites_file": str(paths.splice_sites), "exons_file": str(paths.exons)},
        "compatibility": {"errors": errors, "warnings": warns, "override": bool(ref.get("override_compatibility"))},
        "store": str(paths.base),
        "annotation_notes": {**({"unknown_strand_records": gtf["unknown_strand"]} if gtf["unknown_strand"] else {}),
                             **({"stringtie_annotation": {"path": str(st_gtf), "removed": st_removed}}
                                if st_removed else {})},
    }
    write_manifest(paths.manifest, manifest)
    info = {"paths": paths, "fa": fa, "gtf": gtf, "feature_type": ftype, "feature_type_switched": switched,
            "counts": counts, "use_ss": use_ss,
            "state": {"index_prefix": str(paths.index_prefix), "index_has_splice_sites": use_ss,
                      "no_splice_sites": paths.splice_sites.exists() and paths.splice_sites.stat().st_size == 0,
                      "splice_sites": str(paths.splice_sites), "gtf": str(paths.gtf), "bed12": str(paths.bed12),
                      "stringtie_gtf": str(st_gtf),
                      "genes": gtf["genes"], "genome_bp": fa["total_bp"]}}
    return manifest, info


def projects_using(folder, projects):
    """Names of the projects whose files or settings lead into this folder of the shared store."""
    folder, users = Path(folder).resolve(), []
    for d in projects:
        try:
            text = (d / "project.json").read_text(encoding="utf-8")
            store = (json.loads(text).get("reference") or {}).get("store")
        except (OSError, ValueError, AttributeError):
            users.append(f"{d.name} (its project file cannot be read)")
            continue
        links = [x.resolve() for x in (d / "reference").glob("*/*") if x.is_symlink()]
        if (store and Path(store).expanduser().resolve() == folder) or any(x.is_relative_to(folder) for x in links):
            users.append(d.name)
    return users


def scan_store(store_root):
    """Find usable references under a directory: prepared ones (manifest) and plain FASTA+GTF folders."""
    root = Path(os.path.expanduser(str(store_root)))
    out = []
    if not root.is_dir():
        return out
    for d in sorted(p for p in root.iterdir() if p.is_dir()):
        man = d / "reference_manifest.yaml"
        if man.exists():
            m = C.load_yaml(man)
            out.append({"kind": "prepared", "dir": d, "label": m.get("label") or d.name, "manifest": m,
                        "indexed": bool(index_files(d / "index" / "genome"))})
            continue
        fa = sorted(list(d.glob("*.fa")) + list(d.glob("*.fasta")) + list(d.glob("*.fna"))
                    + list(d.glob("*.fa.gz")) + list(d.glob("*.fasta.gz")) + list(d.glob("*.fna.gz")))
        gtf = sorted(list(d.glob("*.gtf")) + list(d.glob("*.gtf.gz")))
        if fa and gtf:
            extra = f", {len(fa)} FASTA / {len(gtf)} GTF candidates" if len(fa) > 1 or len(gtf) > 1 else ""
            out.append({"kind": "files", "dir": d,
                        "label": f"{d.name} ({fa[0].name} + {gtf[0].name}{extra})",
                        "fasta": fa[0], "gtf": gtf[0], "fastas": fa, "gtfs": gtf, "indexed": False})
    return out
