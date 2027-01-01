"""Run records, no mixture of old and new results, guides, bundles and the update of older project files."""
import json
import os
import shutil
import zipfile
from pathlib import Path

import pytest

from rnaseq_pipeline import PipelineError, config, data_manager, export, migrations, runs, secrets, ui, workflow
from rnaseq_pipeline.project import Project


class Step(workflow.Stage):
    """A small stage whose output is the text in `recipe` (what the user changes) plus its inputs."""

    def __init__(self, key, depends, files, recipe):
        self.key, self.title, self.depends, self.files, self.recipe = key, key, depends, files, recipe

    def revalidate(self, ctx, data):
        made = ctx.project.path(*self.files[0].split("/")).read_text().splitlines()[0]
        return [] if made == f"{self.key}={self.recipe[self.key]}" else ["the recipe changed"]

    def execute(self, ctx):
        what = self.recipe[self.key]
        if isinstance(what, BaseException):
            raise what
        up = "".join(ctx.project.abs(o["path"]).read_text() for d in self.depends for o in ctx.cp.read(d)["outputs"])
        outs = []
        for f in self.files:
            f = ctx.project.path(*f.split("/"))
            f.parent.mkdir(parents=True, exist_ok=True)
            f.write_text(f"{self.key}={what}\n{up}")
            outs.append(f)
        return outs, {}, {}


@pytest.fixture
def box(tmp_path, monkeypatch):
    recipe = dict.fromkeys(("alignment_completed", "count_matrix_completed", "design_confirmed", "deseq2_completed",
                            "report_generated"), "1")
    stages = [Step("alignment_completed", (), ["alignment/bam/a.bam"], recipe),
              Step("count_matrix_completed", ("alignment_completed",), ["counts/gene_count_matrix.tsv"], recipe),
              Step("design_confirmed", (), ["counts/design.json"], recipe),
              Step("deseq2_completed", ("count_matrix_completed", "design_confirmed"),
                   ["results/deseq2/x/full_results.tsv", "results/deseq2/dds.rds"], recipe),
              Step("report_generated", ("deseq2_completed",), ["reports/final_pipeline_report.html"], recipe)]
    monkeypatch.setattr(workflow, "STAGES", stages)
    monkeypatch.setattr(workflow, "BY_KEY", {s.key: s for s in stages})
    monkeypatch.setattr(workflow, "stage_screen", lambda *a: "run")
    p = Project.create("records", tmp_path)
    monkeypatch.setattr(workflow, "require_bulk", lambda ctx: None)       # tested in test_safeguards.py
    p.add_sample("a", source="local", original={"r1": "/data/lab/A sample_S1_L002_R1.fastq.gz", "r2": None})
    p.save()
    p.lock()

    class Box:
        project = p

        def go(self, **k):
            for key, v in k.items():
                recipe[key] = v
            ctx = workflow.Context(p, config.load(), None, {"cpu_cores": 2, "ram_total_gb": 4})
            return workflow.run_pipeline(ctx)

        def stable(self):
            return {str(f.relative_to(p.root)): f.read_text() for d in ("counts", "results", "reports")
                    for f in p.path(d).rglob("*") if f.is_file()}
    yield Box()
    p.unlock()


def test_complete_run_is_recorded_and_kept(box):
    assert box.go()
    rec = runs.latest(box.project)
    assert rec["status"] == "complete" and runs.ID_RE.match(rec["run_id"]) and rec["parent_run"] is None
    assert [s["action"] for s in rec["steps"]] == ["run"] * 5 and rec["samples_in_order"] == ["a"]
    kept = box.project.path("runs", rec["run_id"], "files")
    assert {str(f.relative_to(kept)) for f in kept.rglob("*") if f.is_file()} == {
        *rec["outputs"], "ABOUT_THIS_COPY.txt"}
    assert "results/deseq2/x/full_results.tsv" in rec["outputs"] and not any("bam" in x for x in rec["outputs"])


def test_nothing_to_do_makes_no_record(box):
    box.go()
    assert box.go()
    assert len(runs.history(box.project)) == 1


@pytest.mark.parametrize("stop", ["count_matrix_completed", "deseq2_completed", "report_generated"])
def test_failure_after_a_change_never_shows_a_mixture(box, stop):
    """Alignment gives something new and a later step fails: the usual places hold nothing of the first analysis."""
    box.go()
    first = runs.latest(box.project)
    assert not box.go(alignment_completed="2", **{stop: PipelineError("no")})
    assert all("alignment_completed=1" not in text for text in box.stable().values()), box.stable()
    assert not box.project.path("reports", "final_pipeline_report.html").exists()
    assert runs.latest(box.project) == first                              # still the last verified analysis
    kept = box.project.path("runs", first["run_id"], "files", "reports", "final_pipeline_report.html")
    assert "alignment_completed=1" in kept.read_text()
    failed = runs.history(box.project)[0]
    assert failed["status"] == "failed" and failed["parent_run"] == first["run_id"]
    text = box.project.path("README.txt").read_text()
    assert "not complete" in text and f"runs/{first['run_id']}/files" in text
    assert box.go(**{stop: "1"})
    assert runs.latest(box.project)["run_id"] != first["run_id"]
    assert "The analysis is complete" in box.project.path("README.txt").read_text()


def test_same_result_after_a_rerun_keeps_the_later_results(box):
    box.go()
    before = {f: box.project.abs(f).stat().st_mtime_ns for f in box.stable()}
    ctx = workflow.Context(box.project, config.load(), None, {"cpu_cores": 2, "ram_total_gb": 4})
    assert workflow.run_pipeline(ctx, force={"alignment_completed"})
    assert {f: box.project.abs(f).stat().st_mtime_ns for f in box.stable()} == before
    rec = runs.latest(box.project)
    assert [s["action"] for s in rec["steps"]] == ["run", "reused", "reused", "reused", "reused"]
    assert rec["steps"][0]["reason"] == "run again on request" and rec["same_results_as_parent"]


def test_run_that_was_killed_is_called_interrupted(box):
    box.go()
    d = box.project.path("runs", "20260101T000000Z-0123abcd")
    d.mkdir()
    (d / "run.json").write_text(json.dumps({"run_id": d.name, "status": "running", "steps": []}))
    box.go(report_generated="2")
    assert {r["run_id"]: r["status"] for r in runs.history(box.project)}[d.name] == "interrupted"


def test_interrupt_is_recorded(box):
    assert box.go(deseq2_completed=KeyboardInterrupt()) is False
    rec = runs.history(box.project)[0]
    assert rec["status"] == "interrupted" and rec["steps"][-1]["status"] == "interrupted"


def test_sample_map_and_index(box):
    box.project.add_sample("b", source="ena", accession="SRR1", metadata={"sample_title": "leaf\tday 1"},
                           bio_unit="plant1")
    box.project.samples["b"].update(status="EXCLUDED", fail_reason="excluded by user")
    box.project.state["design"] = {"variable_of_interest": "group", "contrasts": [["T_vs_x", "C"]],
                                   "sample_runs": {"A": ["a"]}}
    box.project.path("counts", "sample_metadata.tsv").write_text("sample\tgroup\tbatch\nA\tT\tb1\n")
    box.project.path("results", "deseq2", "group_T_vs_x_vs_C").mkdir(parents=True)
    runs.write_guides(box.project)
    lines = [x.split("\t") for x in box.project.path("sample_map.tsv").read_text().splitlines()]
    assert tuple(lines[0]) == runs.MAP_COLUMNS and all(len(x) == len(lines[0]) for x in lines)
    a, b = (dict(zip(lines[0], x)) for x in lines[1:])
    assert (a["original_r1"], a["lane"], a["condition"], a["other_factors"]) == (
        "A sample_S1_L002_R1.fastq.gz", "L002", "T", "batch=b1")
    assert (b["original_label"], b["biological_sample"], b["status"], b["reason"]) == (
        "leaf day 1", "plant1", "EXCLUDED", "excluded by user")
    c = json.loads(box.project.path("results_index.json").read_text())["comparisons"][0]
    assert (c["variable"], c["numerator"], c["denominator"]) == ("group", "T_vs_x", "C")  # not split from the name


# ---------------------------------------------------------------- names
def test_names_that_differ_only_in_case(box, tmp_path):
    with pytest.raises(PipelineError, match="upper and lower case"):
        box.project.add_sample("A")
    for n in ("ctl.fastq.gz", "CTL.fastq.gz", "cafe\u0301.fastq.gz", "caf\u00e9.fastq.gz"):
        (tmp_path / n).write_bytes(b"")
    ids = [s["id"] for s in data_manager.pair_files(sorted(tmp_path.glob("*.fastq.gz")))]
    assert len({i.casefold() for i in ids}) == 4


# ---------------------------------------------------------------- bundles
@pytest.fixture
def filled(box, monkeypatch):
    monkeypatch.setattr(secrets, "_values", {})
    secrets.register("person@example.invalid")
    box.go()
    p = box.project
    p.path("pipeline_manifest", "manifest.json").write_text(json.dumps(
        {"where": str(p.root / "counts"), "home": str(Path.home() / "x"), "in": "/data/lab/file", "mail":
         "person@example.invalid", "url": "https://x.invalid/?api_key=abcdef123456"}))
    reads = p.root.parent / "reads.fastq.gz"
    reads.write_bytes(b"READS")
    p.path("data", "fastq", "a.fastq.gz").symlink_to(reads)
    return box


def test_results_bundle_is_private_and_verifiable(filled, tmp_path):
    target, _, left = export.write(filled.project, tmp_path / "out.zip")
    with zipfile.ZipFile(target) as z:
        everything = b"\n".join(z.read(n) for n in z.namelist()).decode(errors="replace")
        names = z.namelist()
    for private in (str(filled.project.root), str(Path.home()), "/data/lab", "person@example", "abcdef123456"):
        assert private not in everything
    assert not any("fastq" in n or n.endswith((".rds", ".bam")) or n.startswith("runs/") for n in names)
    assert "ABOUT_THIS_BUNDLE.json" in names and "needed" in left[0]
    assert export.verify(target) == []
    assert "person@example" in filled.project.path("pipeline_manifest", "manifest.json").read_text()   # source untouched


def test_results_bundle_hides_folder_names_in_every_spelling(filled, tmp_path):
    """MultiQC writes paths without the first slash; the project's folder and the account's home are not always HOME."""
    import pwd
    p, home = filled.project, pwd.getpwuid(os.getuid()).pw_dir
    log = p.path("qc", "multiqc_raw", "multiqc.log")
    log.parent.mkdir(parents=True, exist_ok=True)
    log.write_text(f"Data : {str(p.root)[1:]}/qc\nproject_path: {p.root.parent}\nReport: {str(Path.home())[1:]}/x\n"
                   f"-I{home}/reads/a.fq\nkept: data/raw/a.txt and <x>/data/b.txt\n")
    target, _, _ = export.write(p, tmp_path / "out.zip")
    with zipfile.ZipFile(target) as z:
        text = z.read("qc/multiqc_raw/multiqc.log").decode()
    for private in {str(p.root), str(p.root.parent), str(Path.home()), home} - {"/", "/root"}:
        assert private not in text and private[1:] not in text, private
    assert "Data : <project>/qc" in text and "kept: data/raw/a.txt and <x>/data/b.txt" in text


def test_results_bundle_holds_what_its_report_links_to(filled, tmp_path):
    p = filled.project
    for f in ("featurecounts/featurecounts.summary", "stringtie/merged/gene_tpm_matrix.tsv", "logs/pipeline.log", "alignment/bam/a.bam"):
        p.path(*f.split("/")).parent.mkdir(parents=True, exist_ok=True)
        p.path(*f.split("/")).write_text(f"{p.root}/x person@example.invalid\n")
    outside = p.root.parent / "private.txt"
    outside.write_text("private")
    p.path("reports", "final_pipeline_report.html").write_text(
        "<a href='../featurecounts/featurecounts.summary'>a</a><a href=\"../stringtie/merged/gene_tpm_matrix.tsv\">b</a>"
        "<a href='../logs/pipeline.log#end'>c</a><a href='../alignment/bam/a.bam'>d</a><a href='#top'>e</a>"
        "<a href='../../private.txt'>f</a><a href='https://x.invalid/y.txt'>g</a><a href='../logs/gone.log'>h</a>")
    target, _, _ = export.write(p, tmp_path / "out.zip")
    with zipfile.ZipFile(target) as z:
        names = z.namelist()
        assert "person@" not in z.read("logs/pipeline.log").decode() and str(p.root) not in z.read("logs/pipeline.log").decode()
    assert {"featurecounts/featurecounts.summary", "stringtie/merged/gene_tpm_matrix.tsv", "logs/pipeline.log"} <= set(names)
    assert not any("bam" in n or "private" in n or "gone" in n for n in names) and len(names) == len(set(names))


def test_changed_or_dangerous_bundles_are_noticed(filled, tmp_path):
    good, _, _ = export.write(filled.project, tmp_path / "a.zip")
    data = bytearray(good.read_bytes())
    cut = tmp_path / "cut.zip"
    cut.write_bytes(data[:len(data) // 2])
    assert export.verify(cut)
    for name in ("../evil.txt", "/etc/x", "C:/x", "a\\..\\b"):
        bad = tmp_path / "bad.zip"
        shutil.copy(good, bad)
        with zipfile.ZipFile(bad, "a") as z:
            z.writestr(zipfile.ZipInfo(name), "x")
        assert any("unsafe name" in x for x in export.verify(bad)), name
    folder = tmp_path / "unpacked"
    with zipfile.ZipFile(good) as z:
        z.extractall(folder)
    assert export.verify(folder) == []
    (folder / "counts" / "gene_count_matrix.tsv").write_text("other")
    assert export.verify(folder) == ["changed: counts/gene_count_matrix.tsv"]


def test_project_bundle_states_or_includes_the_linked_reads(filled, tmp_path):
    _, _, left = export.write(filled.project, tmp_path / "a.zip", "project")
    assert "1 linked file" in left[0]
    target, _, left = export.write(filled.project, tmp_path / "b.zip", "project", ("reads",))
    with zipfile.ZipFile(target) as z:
        assert z.read("data/fastq/a.fastq.gz") == b"READS" and left == []


@pytest.mark.parametrize("where", ["exists", "inside", "not zip"])
def test_bundle_never_overwrites(filled, tmp_path, where):
    f = {"exists": tmp_path / "x.zip", "inside": filled.project.root / "x.zip", "not zip": tmp_path / "x.tar"}[where]
    if where == "exists":
        f.write_text("mine")
    with pytest.raises(PipelineError):
        export.write(filled.project, f)
    assert where != "exists" or f.read_text() == "mine"


# ---------------------------------------------------------------- older projects
def _old(project):
    for k in ("schema", "display_name"):
        project.state.pop(k, None)
    for r in project.samples.values():
        r.pop("original_label", None)
    project.save()
    project.unlock()
    return project.state_file.read_bytes()


def test_update_of_an_older_project(box, monkeypatch):
    p, old = box.project, _old(box.project)
    q = Project.open(p.root)
    assert migrations.pending(q.state)[1] and p.state_file.read_bytes() == old             # preview changes nothing
    q.lock()
    assert q.state["schema"] == migrations.CURRENT
    assert q.samples["a"]["original_label"] == "A sample_S1_L002_R1.fastq.gz"
    copies = list(q.path("superseded").glob("project-file-1-*.json"))
    assert len(copies) == 1 and copies[0].read_bytes() == old
    assert migrations.apply(q) == []                                                        # only once
    migrations.rollback(q)
    q.unlock()
    assert p.state_file.read_bytes() == old


def test_project_of_a_newer_version_is_refused_unchanged(box):
    p = box.project
    p.state["schema"] = 99
    p.save()
    p.unlock()
    before = p.state_file.read_bytes()
    with pytest.raises(PipelineError, match="newer version"):
        Project.open(p.root).lock()
    assert p.state_file.read_bytes() == before


def test_unwritable_guide_does_not_fail_a_run(box, monkeypatch):
    monkeypatch.setattr(runs, "write_text", lambda *a: (_ for _ in ()).throw(OSError("full")))
    warned = []
    monkeypatch.setattr(ui, "warn", warned.append)
    assert box.go() and any("guide" in w for w in warned)
    assert os.path.exists(box.project.path("runs", "latest.json"))
