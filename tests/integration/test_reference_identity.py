"""References are identified by content: an index is used only if it demonstrably belongs to this genome, annotation
and request. Real HISAT2 on tiny genomes."""
import multiprocessing
import os
import random
import subprocess

import pytest
from conftest import have

from rnaseq_pipeline import PipelineError, config, reference_manager as R

pytestmark = pytest.mark.skipif(not have("hisat2-build", "hisat2-inspect", "samtools", "hisat2_extract_splice_sites.py"),
                                reason="HISAT2/samtools not available")
GTF = "".join(f'c1\tt\texon\t{a}\t{b}\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n' for a, b in ((101, 300), (501, 700)))


def genome(n=3000, seed=5):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


@pytest.fixture
def files(tmp_path):
    src = tmp_path / "my files"
    src.mkdir()
    (src / "g.fa").write_text(f">c1 first\n{genome()}\n>c2\n{genome(1000, 6)}\n")
    (src / "a.gtf").write_text(GTF)
    return src


def cfg_with(ss=False, extra=()):
    cfg = config.load()
    cfg["hisat2_build"].update(use_splice_sites_in_index=ss, extra_args=list(extra))
    return cfg


def prepare(tmp_path, files, cfg=None, **ref):
    ref = {"kind": "custom", "fasta": str(files / "g.fa"), "gtf": str(files / "a.gtf"), "label": "toy", **ref}
    ref.setdefault("id", R.custom_id(ref["fasta"], ref["gtf"]))
    ref.setdefault("store", str(tmp_path / "store" / ref["id"]))
    (tmp_path / "store").mkdir(exist_ok=True)
    return R.prepare(ref, cfg or cfg_with(), 1, 4, 4, tmp_path / "log")[1]["state"]


def indexed_sequence(state):
    out = subprocess.run(["hisat2-inspect", state["index_prefix"]], capture_output=True, text=True, check=True).stdout
    return "".join(x for x in out.split(">c2")[0].splitlines()[1:])


def change_one_base(path):
    """Same name, size and modification time; one base differs."""
    st, text = path.stat(), path.read_text()
    i = text.index("\n") + 1500
    path.write_text(text[:i] + ("A" if text[i] != "A" else "C") + text[i + 1:])
    os.utime(path, ns=(st.st_atime_ns, st.st_mtime_ns))
    return path.read_text().splitlines()[1]


def index_time(state):
    return os.stat(state["index_prefix"] + ".1.ht2").st_mtime_ns


def test_unchanged_reference_is_not_built_again(tmp_path, files):
    first = prepare(tmp_path, files)
    again = prepare(tmp_path, files)
    assert index_time(first) == index_time(again) and first["index_prefix"] == again["index_prefix"]


def test_one_changed_base_gives_a_new_index(tmp_path, files):
    first = prepare(tmp_path, files)
    old = indexed_sequence(first)
    new = change_one_base(files / "g.fa")
    state = prepare(tmp_path, files, **{k: first[k] for k in ("source_fasta", "source_gtf", "store") if k in first})
    assert indexed_sequence(state) == new != old
    assert indexed_sequence(first) == old               # results of other projects keep their reference


def test_changed_annotation_gives_new_splice_sites_and_bed(tmp_path, files):
    first = prepare(tmp_path, files, cfg_with(ss=True))
    before = [open(first[k]).read() for k in ("splice_sites", "bed12")]
    st = (files / "a.gtf").stat()
    (files / "a.gtf").write_text(GTF.replace("501", "511"))
    os.utime(files / "a.gtf", ns=(st.st_atime_ns, st.st_mtime_ns))
    state = prepare(tmp_path, files, cfg_with(ss=True))
    after = [open(state[k]).read() for k in ("splice_sites", "bed12")]
    assert before[0] != after[0] and before[1] != after[1]
    out = subprocess.run(["hisat2-inspect", "--ss", state["index_prefix"]], capture_output=True, text=True).stdout
    assert out.split("\t")[1:3] == ["299", "510"]


@pytest.mark.parametrize("second", [dict(ss=True), dict(extra=["--large-index"])], ids=["splice-sites", "large-index"])
def test_other_build_options_do_not_touch_the_first_index(tmp_path, files, second):
    first = prepare(tmp_path, files)
    before = index_time(first)
    state = prepare(tmp_path, files, cfg_with(**second))
    assert state["index_prefix"] != first["index_prefix"] and index_time(first) == before
    assert R.index_files(state["index_prefix"])[0].suffix == (".ht2l" if "extra" in second else ".ht2")
    assert prepare(tmp_path, files, cfg_with(**second))["index_prefix"] == state["index_prefix"]
    assert prepare(tmp_path, files)["index_prefix"] == first["index_prefix"]


def test_damaged_index_is_not_used(tmp_path, files):
    first = prepare(tmp_path, files)
    part = first["index_prefix"] + ".2.ht2"
    data = bytearray(open(part, "rb").read())
    data[len(data) // 2] ^= 1
    st = os.stat(part)
    open(part, "wb").write(data)
    os.utime(part, ns=(st.st_atime_ns, st.st_mtime_ns))
    state = prepare(tmp_path, files)
    assert state["index_prefix"] != first["index_prefix"]
    assert indexed_sequence(state) == (files / "g.fa").read_text().splitlines()[1]


@pytest.mark.parametrize("match", [True, False], ids=["same-genome", "other-genome-same-names"])
@pytest.mark.parametrize("ss", [False, True], ids=["plain", "with-splice-sites"])
def test_index_of_unknown_origin_is_proven_or_replaced(tmp_path, files, match, ss):
    """An index the user supplies, and one an older version left in the store without a record of its inputs."""
    other = tmp_path / "other.fa"
    other.write_text((files / "g.fa").read_text())
    if not match:
        change_one_base(other)
    prefix = tmp_path / "theirs" / "idx"
    prefix.parent.mkdir()
    extra = []
    if ss:
        for script, name in (("hisat2_extract_splice_sites.py", "ss"), ("hisat2_extract_exons.py", "ex")):
            with open(tmp_path / name, "w") as f:
                subprocess.run([script, files / "a.gtf"], stdout=f, check=True)
        extra = ["--ss", tmp_path / "ss", "--exon", tmp_path / "ex"]
    subprocess.run(["hisat2-build", "-q", *extra, other, prefix], check=True, capture_output=True)
    imported = prepare(tmp_path, files, cfg_with(ss="auto" if match else False), external_index=str(prefix))
    assert imported["index_has_splice_sites"] == (ss and match)
    assert indexed_sequence(imported) == (files / "g.fa").read_text().splitlines()[1]
    assert ("imported" in imported["index_prefix"]) == match
    assert sorted(p.name for p in prefix.parent.iterdir()) == [f"idx.{i}.ht2" for i in range(1, 9)]


def catalog_package(files):
    url = "file://" + str(files).replace(" ", "%20")
    for name in ("g.fa", "a.gtf"):
        subprocess.run(["gzip", "-kf", files / name], check=True)
    return {"organism": "toy", "genome": {"url": f"{url}/g.fa.gz"}, "annotation": {"url": f"{url}/a.gtf.gz"}}


def test_edited_catalogue_genome_is_noticed(tmp_path, files):
    ref = dict(kind="catalog", id="toy", package=catalog_package(files))
    first = prepare(tmp_path, files, **ref)
    prepared = tmp_path / "store" / "toy" / "genome" / "genome.fa"
    good = prepared.read_text()
    change_one_base(prepared)
    state = prepare(tmp_path, files, **ref)
    assert prepared.read_text() == good
    assert indexed_sequence(state) == good.splitlines()[1] and state["index_prefix"] == first["index_prefix"]


def test_changed_prepared_reference_is_refused(tmp_path, files):
    prepare(tmp_path, files, kind="catalog", id="toy", package=catalog_package(files))
    d = tmp_path / "store" / "toy"
    ref = dict(kind="existing", id="toy", fasta=str(d / "genome" / "genome.fa"), gtf=str(d / "annotation" / "annotation.gtf"))
    prepare(tmp_path, files, **ref)
    change_one_base(d / "genome" / "genome.fa")
    with pytest.raises(PipelineError, match="changed after it was prepared"):
        prepare(tmp_path, files, **ref)


def test_sequence_without_any_known_base(tmp_path, files):
    """HISAT2 leaves out sequences of N only; that is no reason to reject the index."""
    with open(files / "g.fa", "a") as f:
        f.write(">gap\n" + "N" * 200 + "\n")
    assert prepare(tmp_path, files)["index_prefix"]


def _prepare_in_process(tmp_path, files, queue):
    state = prepare(tmp_path, files)
    queue.put((state["index_prefix"], index_time(state)))


def test_two_processes_share_one_build(tmp_path, files):
    ctx = multiprocessing.get_context("spawn")
    q = ctx.Queue()
    jobs = [ctx.Process(target=_prepare_in_process, args=(tmp_path, files, q)) for _ in range(3)]
    for j in jobs:
        j.start()
    results = {q.get(timeout=45) for _ in jobs}
    for j in jobs:
        j.join(30)
        assert j.exitcode == 0
    assert len(results) == 1
