"""F15: the exported environment is the one the programs really ran from, checked one by one."""
import json
import os
from pathlib import Path

import pytest
import yaml

from rnaseq_pipeline import config, environment_manager, runner


def conda_env(prefix, programs=(), packages=()):
    (prefix / "conda-meta").mkdir(parents=True)
    (prefix / "bin").mkdir()
    for name, version in packages:
        (prefix / "conda-meta" / f"{name}-{version}-h0_0.json").write_text(json.dumps({"name": name}))
    for x in programs:
        f = prefix / "bin" / x
        f.write_text("#!/bin/sh\necho 1\n")
        f.chmod(0o755)
    return prefix


def conda(path, broken="", micromamba=False):
    """A stand-in for the conda program: answers from the environment's own records."""
    refuse = 'case "$*" in *--no-builds*) echo "The following argument was not expected: --no-builds" >&2; exit 109;; esac' \
        if micromamba else ":"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"""#!/bin/sh
for a in "$@"; do case "$p" in -p) prefix="$a";; esac; p="$a"; done
case "$prefix" in *{broken or '/none/'}*) echo "EnvironmentLocationNotFound: damaged" >&2; exit 1;; esac
{refuse}
if [ "$1" = list ]; then ls "$prefix/conda-meta"; exit 0; fi
echo "name: $(basename "$prefix")"; echo "dependencies:"
for f in "$prefix"/conda-meta/*.json; do b=$(basename "$f" -h0_0.json); echo "- ${{b%-*}}=${{b##*-}}"; done
echo "prefix: $prefix"
""")
    path.chmod(0o755)
    return path


@pytest.fixture
def base(tmp_path, monkeypatch):
    for v in ("MAMBA_ROOT_PREFIX", "CONDA_ROOT", "CONDA_PREFIX"):
        monkeypatch.delenv(v, raising=False)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setitem(runner._tool_env, "path_prefix", [])
    monkeypatch.setitem(runner._tool_env, "extra", {})
    monkeypatch.setenv("PATH", "/usr/bin:/bin")
    return tmp_path


def environments(root):
    cfg = config.load()
    cfg["environment"]["conda_root"] = str(root)
    env = environment_manager.Environments(cfg)
    env.activate()
    return env


def exported(out):
    docs = list(yaml.safe_load_all((out / "environment.yml").read_text()))
    return {d["name"]: d["dependencies"] for d in docs}


def test_two_environments(base):
    root = base / "conda"
    conda(root / "bin" / "conda")
    conda_env(root / "envs" / "rnaseq-tools", ["hisat2"], [("hisat2", "2.2.1")])
    conda_env(root / "envs" / "rnaseq-r", ["Rscript"], [("r-base", "4.3.3")])
    environments(root).export(base / "out")
    assert exported(base / "out") == {"rnaseq-tools": ["hisat2=2.2.1"], "rnaseq-r": ["r-base=4.3.3"]}


def test_single_active_environment_is_exported_not_a_configured_one_that_is_unused(base, monkeypatch):
    """conda install: everything runs from the environment on PATH, while old default environments still exist."""
    root = base / "conda"
    conda(root / "bin" / "conda")
    one = conda_env(root / "envs" / "rnaseq", ["hisat2", "Rscript"], [("hisat2", "2.2.2"), ("r-base", "4.4.1")])
    monkeypatch.setenv("PATH", f"{one / 'bin'}:/usr/bin:/bin")
    environments(root).export(base / "out")
    assert exported(base / "out") == {"rnaseq": ["hisat2=2.2.2", "r-base=4.4.1"]}


def test_micromamba(base):
    root = base / "conda"
    conda(root / "bin" / "mamba", micromamba=True)
    conda_env(root / "envs" / "rnaseq-tools", ["hisat2"], [("hisat2", "2.2.1")])
    environments(root).export(base / "out")
    assert exported(base / "out") == {"rnaseq-tools": ["hisat2=2.2.1"]}


def test_one_failed_export_is_named_and_the_other_kept(base):
    root = base / "conda"
    conda(root / "bin" / "conda", broken="rnaseq-r")
    conda_env(root / "envs" / "rnaseq-tools", ["hisat2"], [("hisat2", "2.2.1")])
    conda_env(root / "envs" / "rnaseq-r", ["Rscript"], [("r-base", "4.3.3")])
    env = environments(root)
    env.export(base / "out")
    assert exported(base / "out") == {"rnaseq-tools": ["hisat2=2.2.1"]}
    assert any("r:" in p and "damaged" in p for p in env.export_problems)


def test_stale_export_of_an_earlier_run_is_not_kept(base):
    out = base / "out"
    out.mkdir()
    (out / "environment.yml").write_text("name: earlier\ndependencies: [hisat2=2.1.0]\n")
    (out / "package_versions.txt").write_text("hisat2 2.1.0\n")
    environments(base / "conda").export(out)            # this time nothing runs from conda
    assert not (out / "environment.yml").exists() and not (out / "package_versions.txt").exists()


def test_personal_library_that_replaces_a_package_is_reported(base):
    from rnaseq_pipeline import dependency_manager
    own, mine = base / "R" / "library", base / "home" / "R"
    for d in (own / "DESeq2", mine / "DESeq2", own / "ggplot2"):
        d.mkdir(parents=True)
    r = base / "Rscript"
    r.write_text(f"""#!/bin/sh
if [ "$1" = --version ]; then echo "Rscript (R) version 4.3.3 (2024-02-29)"; exit 0; fi
echo "DESeq2 1.40.0 {mine}"; echo "ggplot2 3.5.0 {own}"; echo ".Library {own}"
""")
    r.chmod(0o755)
    info, _ = dependency_manager.detect_r(r)
    assert list(info["shadowed"]) == ["DESeq2"]
    assert any("DESeq2" in c and str(mine) in c for c in dependency_manager.conflicts(info))


def test_two_versions_of_a_program(base, monkeypatch):
    from rnaseq_pipeline import dependency_manager
    for d, v in (("a", "2.2.1"), ("b", "2.1.0")):
        f = base / d / "hisat2"
        f.parent.mkdir()
        f.write_text(f"#!/bin/sh\necho 'hisat2-align-s version {v}'\n")
        f.chmod(0o755)
    monkeypatch.setenv("PATH", os.pathsep.join([str(base / "a"), str(base / "b"), "/usr/bin", "/bin"]))
    found = [c for c in dependency_manager.conflicts() if c.startswith("hisat2:")]
    assert len(found) == 1 and "2.2.1 is used" in found[0] and str(Path(base / "b" / "hisat2")) in found[0]


def test_an_export_without_any_package_is_a_problem_not_a_crash(base):
    """micromamba writes "dependencies:" with nothing behind it for an environment without package records."""
    root = base / "conda"
    conda(root / "bin" / "conda")
    (root / "bin" / "conda").write_text('#!/bin/sh\n[ "$1" = list ] && exit 0\necho "name: x"; echo "dependencies:"\n')
    conda_env(root / "envs" / "rnaseq-tools", ["hisat2"], [])
    env = environments(root)
    files = env.export(base / "out", {"os": "Linux"})
    names = [f.name for f in files]
    assert "system_information.txt" in names and not [n for n in names if n.startswith("environment")]
    assert len(env.export_problems) == 1 and "no package is listed" in env.export_problems[0]


@pytest.mark.parametrize("record, files, refused", [
    ({"exportable": True, "files": [], "problems": ["tools: conda could not export /x: no package is listed"]}, [], False),
    ({"exportable": True, "files": ["environment.yml", "package_versions.txt"], "problems": []}, [], True),
    ({"exportable": True, "files": ["environment.yml", "package_versions.txt"], "problems": ["r: damaged"]},
     ["package_versions.txt"], True),
    ({"exportable": True, "files": ["environment.yml", "package_versions.txt"], "problems": ["r: damaged"]},
     ["environment.yml", "package_versions.txt"], False)])
def test_report_names_a_list_that_could_not_be_made_and_still_notices_a_lost_one(tmp_path, record, files, refused):
    from types import SimpleNamespace
    from rnaseq_pipeline import report_manager
    for d in ("pipeline_manifest", "logs", "reports"):
        (tmp_path / d).mkdir()
    for f in ["manifest.yaml", "system_information.txt", "R_sessionInfo.txt", *files]:
        (tmp_path / "pipeline_manifest" / f).write_text("x")
    (tmp_path / "logs" / "software_versions.tsv").write_text("x")
    (tmp_path / "pipeline_manifest" / "manifest.json").write_text(json.dumps({"conda_export": record}))
    page = report_manager._repro_list(SimpleNamespace(path=tmp_path.joinpath), tmp_path / "reports")
    assert ("(missing)" in page) is refused                 # this text makes the check of the finished report fail
    for problem in record["problems"]:
        assert problem in page


def test_a_package_list_that_fails_is_a_named_problem(base):
    root = base / "conda"
    conda(root / "bin" / "conda")
    f = root / "bin" / "conda"
    f.write_text(f.read_text().replace('ls "$prefix/conda-meta"; exit 0', "exit 1"))
    conda_env(root / "envs" / "rnaseq-tools", ["hisat2"], [("hisat2", "2.2.1")])
    env = environments(root)
    env.export(base / "out")
    assert (base / "out" / "environment.yml").exists() and not (base / "out" / "package_versions.txt").exists()
    assert len(env.export_problems) == 1 and "could not list" in env.export_problems[0]
