"""Names, long paths and a reference shared by two projects."""
import json
import os

import pytest

from rnaseq_pipeline import PipelineError, cli, reference_manager, runs, ui
from rnaseq_pipeline.project import Project


@pytest.fixture
def shared(tmp_path):
    """Two projects with the same sample name and one prepared reference."""
    ref = tmp_path / "store" / "Yeast_R64"
    ref.mkdir(parents=True)
    (ref / "genome.fa").write_text(">I\nACGT\n")
    (ref / "annotation.gtf").write_text("x")
    out = []
    for name in ("one", "two"):
        p = Project.create(name, tmp_path / "projects")
        reads = tmp_path / f"{name}_reads"
        reads.mkdir()
        (reads / "S1.fastq").write_text(name)
        p.add_sample("S1", source="local", original={"r1": str(reads / "S1.fastq"), "r2": None})
        p.state["reference"] = {"label": "Yeast", "store": str(ref)}
        p.save()
        out.append(p)
    return ref, out


def test_two_projects_share_a_reference_and_a_sample_name(shared):
    ref, (one, two) = shared
    assert one.state["uuid"] != two.state["uuid"] if "uuid" in one.state else one.root != two.root
    one.samples["S1"].update(status="EXCLUDED", fail_reason="x")
    one.save()
    assert Project.open(two.root).samples["S1"].get("status") != "EXCLUDED"
    assert reference_manager.projects_using(ref, [one.root, two.root]) == [one.root.name, two.root.name]
    assert reference_manager.projects_using(ref.parent / "Other", [one.root, two.root]) == []


def test_a_reference_in_use_is_not_deleted(shared, monkeypatch, capsys):
    ref, (one, two) = shared
    app = cli.App.__new__(cli.App)
    app.cfg, app.projects_dir = {"reference_store": str(ref.parent)}, one.root.parent
    monkeypatch.setattr(reference_manager, "scan_store", lambda s: [{"dir": ref, "label": "Yeast"}])
    monkeypatch.setattr(ui, "choose", lambda *a, **k: 0)
    monkeypatch.setattr(ui, "ask", lambda *a, **k: ref.name)            # even if the name is typed
    app.delete_reference()
    assert ref.is_dir() and "used by RNAseq_one, RNAseq_two" in " ".join(capsys.readouterr().out.split())
    for p in (one, two):
        f = p.root / "project.json"
        f.write_text(json.dumps(dict(json.loads(f.read_text()), reference=None)))
    app.delete_reference()
    assert not ref.exists()


def test_one_file_is_never_two_samples(tmp_path):
    """A folder and a file inside it: single-end reads used to become the samples 'a' and 'a_2'."""
    from rnaseq_pipeline import data_manager
    (tmp_path / "a.fastq").write_text("x")
    (tmp_path / "b.fastq").write_text("y")
    samples = data_manager.pair_files(data_manager.find_fastqs([tmp_path, tmp_path / "a.fastq"]))
    p = Project.create("copies", tmp_path / "projects")
    with pytest.raises(PipelineError, match="used twice"):
        data_manager.import_local(p, samples)
    assert not p.samples and not list(p.path("data", "fastq").iterdir())


def test_a_damaged_project_counts_as_a_user(shared):
    ref, (one, _) = shared
    (one.root / "project.json").write_text("{")
    assert "cannot be read" in reference_manager.projects_using(ref, [one.root])[0]


@pytest.mark.parametrize("name", ["CON", "aux", "..", "a/b", "a\\b", "-x", "a b", "\u00e9tude", "x" * 65, ""])
def test_names_that_cannot_be_a_folder_everywhere(tmp_path, name):
    with pytest.raises((ValueError, PipelineError)):
        Project.create(name, tmp_path)
    assert not list(tmp_path.iterdir())


def test_long_path(tmp_path):
    deep = tmp_path
    while len(str(deep)) < 700:
        deep = deep / ("d" * 60)
    p = Project.create("n" * 64, deep)
    p.add_sample("S" * 64, source="local", original={"r1": "/x/y.fastq.gz", "r2": None})
    p.save()
    runs.write_guides(p)
    q = Project.open(p.root)
    assert list(q.samples) == ["S" * 64] and "S" * 64 in (p.root / "sample_map.tsv").read_text()
    assert len(os.fsencode(str(p.root))) > 700
