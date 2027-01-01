import logging
import urllib.error
from pathlib import Path
import pytest
from rnaseq_pipeline import (PipelineError, config, design, entrez, logger, net, qc_manager,
                             workflow as w, ui, secrets, environment_manager, r_bridge)
from rnaseq_pipeline.project import Project


@pytest.fixture
def ctx(tmp_path):
    p = Project.create("demo", tmp_path)
    p.state.update(read_type="single", reference={"label": "toy", "index_prefix": "idx"})
    p.add_sample("A", source="local", reads={"R1": 3}, r1="A.fq")
    p.path("A.fq").write_text("@r1\nACGT\n+\nIIII\n"*3)
    return w.Context(p, p.config(), None, dict(cpu_cores=2, ram_total_gb=8, ram_available_gb=7))


def test_failed_entrez_request_is_private(tmp_path, monkeypatch):
    email = "reviewer+test@example.invalid"
    logger.init_base_logging()
    logger.attach_project(tmp_path)
    entrez.configure({"ncbi": {"email": email, "api_key": "placeholder123"}})
    def fail(req, **kw):
        raise urllib.error.HTTPError(req.full_url, 400, "bad", {}, None)
    monkeypatch.setattr(net.urllib.request, "urlopen", fail)
    try:
        with pytest.raises(PipelineError) as caught:
            entrez._get("esearch.fcgi", {"term": "fixture"}, retries=1)
        ui.explain_failure(caught.value)
        logging.getLogger("rnaseq").error("test %s", email)
    finally:
        logger.detach_project()
        entrez.configure({})
    for name in ("pipeline.log", "pipeline_errors.log"):
        log = (tmp_path/name).read_text()
        assert "esearch" in log
        assert "reviewer" not in log and "placeholder123" not in log
    assert "reviewer" not in secrets.scrub("email=reviewer%40example.invalid")


def test_design_reopens_and_requires_confirmation(ctx, monkeypatch):
    p = ctx.project
    t = design.new_table(["A", "B", "C", "D"])
    for s in t["rows"]:
        t["rows"][s]["condition"] = "WT" if s in "AB" else "Mut"
    design.save_confirmed(p, t, "~ condition", "WT", [["Mut", "WT"]])
    monkeypatch.setattr(ui, "choose", lambda *a, **k: 8)
    assert not design.interactive(p, list(t["rows"]), {}, ctx.cfg)
    assert p.state["design_draft"] == t


def test_design_changed_cohort_never_reuses_old_rows(ctx, monkeypatch):
    p = ctx.project
    t = design.new_table(["A", "B"])
    t["rows"]["A"]["condition"] = "old"
    design.save_confirmed(p, t, "~ condition", "WT", [["Mut", "WT"]])
    monkeypatch.setattr(ui, "choose", lambda *a, **k: 8)
    assert not design.interactive(p, ["A", "C"], {}, ctx.cfg)
    assert p.state["design_draft"] == design.new_table(["A", "C"])


@pytest.fixture
def aligned(ctx, monkeypatch):
    """One aligned sample; `aligned()` runs the stage again and returns how often HISAT2 was started."""
    p, calls = ctx.project, []
    for i in range(1, 9):
        p.path("reference", "index", f"g.{i}.ht2").write_text(f"part {i}")
    p.path("ss.txt").write_text("c1\t1\t9\t+\n")
    p.state["reference"].update(index_prefix=str(p.path("reference", "index", "g")), splice_sites=str(p.path("ss.txt")))

    def align(project, sid, *a):
        calls.append(sid)
        for f in (p.path("alignment", "bam", f"{sid}.sorted.bam"), p.path("alignment", "bam", f"{sid}.sorted.bam.bai"),
                  p.path("alignment", "reports", f"{sid}.hisat2.summary")):
            f.write_text(f"made by run {len(calls)}")
    monkeypatch.setattr(w.alignment, "align_sample", align)
    monkeypatch.setattr(w.bam_manager, "validate_bam", lambda *a: (True, [], {"primary": 3}))
    monkeypatch.setattr(w.alignment, "parse_hisat2_summary", lambda *a: {"total": 3, "overall_alignment_rate": 95})
    versions = {"hisat2": "2.2.1", "samtools": "1.20"}
    if hasattr(w.dependency_manager, "version_of"):
        monkeypatch.setattr(w.dependency_manager, "version_of", versions.get)

    def run():
        calls.clear()
        w.AlignmentStage().execute(ctx)
        return len(calls)
    run.versions = versions
    assert run() == 1
    return run


def test_unchanged_alignment_is_reused(ctx, aligned):
    assert aligned() == 0
    ctx.threads += 1                                   # does not change the alignments
    assert aligned() == 0


@pytest.mark.parametrize("change", ["index", "splice sites", "reads", "trimmed", "settings", "extra", "version", "manual",
                                    "bam", "bai", "summary"])
def test_stale_alignment(ctx, aligned, change):
    p, hp = ctx.project, ctx.cfg["hisat2_parameters"]
    if change == "index":                              # same names, same size
        p.path("reference", "index", "g.3.ht2").write_text("part X")
    elif change == "splice sites":
        p.path("ss.txt").write_text("c1\t2\t9\t+\n")
    elif change == "reads":
        p.path("A.fq").write_text(p.path("A.fq").read_text().replace("ACGT", "ACGA"))
    elif change == "trimmed":
        p.path("t.fq").write_text("@r1\nACG\n+\nIII\n" * 3)
        p.samples["A"]["trimmed"] = {"r1": "t.fq", "r2": None, "expected_reads_per_file": 3}
    elif change == "settings":
        hp["dta"] = not hp.get("dta")
    elif change == "extra":
        hp["extra_args"] = ["--very-sensitive"]
    elif change == "version":
        aligned.versions["hisat2"] = "2.2.3"
    elif change == "manual":
        ctx.force.add("alignment_completed")
        w.AlignmentStage().forget_evidence(ctx)
    else:
        f = w.alignment.outputs(p, "A")[["bam", "bai", "summary"].index(change)]
        f.write_text(f.read_text().replace("run 1", "run 9"))
    assert aligned() == 1
    assert aligned() == 0


@pytest.mark.parametrize("selection", ["subset", "excluded", "failed", "reordered", "regrouped"])
def test_stale_cohort(ctx, selection):
    p = ctx.project
    p.add_sample("B", source="local")
    st = w.CountMatrixStage()
    st.depends = ()
    ctx.cp.write(st.key, [], params={"samples": ["A", "B"]})
    assert w.stage_status(ctx, st)[0] == "VALID"
    if selection == "subset":
        p.state["selected_samples"] = ["A"]
    elif selection == "reordered":
        p.state["samples"] = {k: p.samples[k] for k in ("B", "A")}
    elif selection == "regrouped":
        ctx.cp.write(st.key, [], params={"samples": ["A", "B"], "biological_units": {"A": "A", "B": "B"}})
        assert w.stage_status(ctx, st)[0] == "VALID"
        p.samples["B"]["bio_unit"] = "A"               # B is now a second lane of A
    else:
        p.samples["B"]["status"] = selection.upper()
    assert w.stage_status(ctx, st)[0] == "INVALID"


@pytest.mark.parametrize("old,new", [(5, 0), (0, 5), (5, 10)])
@pytest.mark.parametrize("provider", ["ena", "sra"])
def test_pilot(ctx, monkeypatch, old, new, provider):
    p = ctx.project
    p.samples["A"].update(source=provider, layout="SINGLE", accession="SRR123456",
                          pilot_max_reads=old, download={"files": [["url", "md5", 20]]})
    ctx.cfg["download"]["max_reads"] = new
    def download(*args, **kw):
        dest = Path(args[2 if provider == "sra" else 1])
        assert dest != p.path("data", "fastq")
        path = dest/"SRR123456.fastq.gz"
        path.write_bytes(b"new")
        return path, None
    monkeypatch.setattr(w.ena_manager, "download_run", download)
    monkeypatch.setattr(w.sra_manager, "download_run", download)
    w.DataStage().execute(ctx)
    assert p.fastqs("A")[0].read_bytes() == b"new"
    assert p.path("A.fq").read_text().startswith("@r1")


def test_refresh_fastqc(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(qc_manager, "fastqc_ok", lambda *a: True)
    monkeypatch.setattr(qc_manager.runner, "run", lambda cmd, **kw: calls.append(cmd))
    qc_manager.run_fastqc(["same.fastq.gz"], tmp_path, tmp_path, 1, None, "trim")
    assert calls and "same.fastq.gz" in calls[0]


def test_report_tracks_optional_outputs():
    assert {"stringtie_completed", "bam_qc_completed"} <= set(w.ReportStage.depends)


def test_path_conda_export(tmp_path, monkeypatch):
    env = environment_manager.Environments(config.load())
    (tmp_path/"conda-meta").mkdir()
    monkeypatch.setattr(env, "conda_bin", lambda: "micromamba")
    monkeypatch.setattr(env, "prefix", lambda k: None)
    monkeypatch.setattr(env, "rscript", lambda: None)
    monkeypatch.setattr(w.runner, "which", lambda k: tmp_path/"bin"/"hisat2")
    monkeypatch.setattr(w.runner, "tool_streams", lambda *a, **k: (0, "dependencies: [samtools]", ""))
    env.export(tmp_path)
    assert "samtools" in (tmp_path/"environment.yml").read_text()


def test_refit_audit(tmp_path):
    samples = list("ABCDEFG")
    params = {"out_dir": tmp_path, "variables": ["condition"]}
    f = tmp_path/"replacements.tsv"
    head = "gene_id\tsample\toriginal\tfitted\n"
    f.write_text(head+"g\tA\t999\t4\n")
    def result():
        return r_bridge._fitted_means(params, {"replacement_count": 1}, {"g": [999]+[4]*6},
                                      samples, {s: {"condition": "W"} for s in samples}, dict.fromkeys(samples, 1))
    assert result() == {"g": 4}
    f.write_text(head+"g\tA\t999\t8\n")
    with pytest.raises(ValueError):
        result()


def test_validation_policy_changes(ctx, monkeypatch):
    calls = []
    def check(*a, **k):
        calls.append(1)
        return [{"sample": "A", "reads": 3, "status": "PASS"}]
    monkeypatch.setattr(w.fastq_validator, "validate_many", check)
    for value in (33, 64):
        ctx.cfg["fastq_validation"]["quality_offset"] = value
        monkeypatch.setattr(w.fastq_validator, "write_report", lambda *a: None)
        w.validate_fastqs(ctx, {"A": ctx.project.fastqs("A")}, ctx.project.path("test.tsv"), "test")
    assert len(calls) == 2


def test_custom_identity(tmp_path):
    fa, gt = tmp_path/"f", tmp_path/"g"
    fa.write_text(">same\nAAAA")
    gt.write_text("test")
    old = w.reference_manager.custom_id(fa, gt)
    fa.write_text(">same\nTTTT")
    assert old != w.reference_manager.custom_id(fa, gt)


def test_disabled_report(ctx):
    ctx.cfg["stringtie_parameters"]["enabled"] = False
    skipped = ctx.project.path("stringtie", "SKIPPED.txt")
    skipped.write_text("disabled")
    from rnaseq_pipeline import report_manager
    block = report_manager.abundance_section(ctx.project, ctx.project.path("reports"), ctx.cfg)
    assert "SKIPPED.txt" in block and "gene_tpm" not in block


def test_sanitized_sample_collision():
    with pytest.raises(PipelineError):
        w.check_unit_names(["x y", "x_y"])


def test_setup_preview_never_installs(monkeypatch):
    from rnaseq_pipeline import setup_runtime
    monkeypatch.setattr(setup_runtime, "manager", lambda: pytest.fail("network"))
    from types import SimpleNamespace
    cfg = config.load_yaml(config.DEFAULT_CONFIG)
    monkeypatch.setattr(config, "load", lambda *a, **k: cfg)
    assert setup_runtime.run(True, False, SimpleNamespace(cfg=cfg)) == 0
