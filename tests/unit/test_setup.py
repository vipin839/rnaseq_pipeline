"""--setup: every failure keeps the working installation, and an intact one costs nothing. No network is used here;
the real installation is exercised by packaging/acceptance.sh (see docs/TESTING.md)."""
import fcntl
import hashlib
import io
import os
import re
import subprocess
from types import SimpleNamespace

import pytest
import yaml

from conftest import ROOT as REPO
from rnaseq_pipeline import PACKAGE_DIR, PipelineError, Terminated, cli, config, dependency_manager, environment_manager
from rnaseq_pipeline import secrets
from rnaseq_pipeline import setup_runtime as S
from rnaseq_pipeline import ui

PROGRAM = f"""#!/bin/sh
# stand-in for the package installer: makes the folders of an environment
while [ $# -gt 0 ]; do [ "$1" = -p ] && p="$2"; shift; done
mkdir -p "$p/conda-meta" "$p/bin"
echo "{{}}" > "$p/conda-meta/hisat2-2.2.3-h0_0.json"
for x in {' '.join(S.PROGRAMS)} Rscript; do printf '#!/bin/sh\\nexit 0\\n' > "$p/bin/$x"; chmod 755 "$p/bin/$x"; done
echo "installed into $p; proxy $https_proxy"
"""


@pytest.fixture
def box(tmp_path, monkeypatch):
    """An empty user folder, an accepted installer and a list of what was downloaded and checked."""
    log = SimpleNamespace(downloads=[], verified=[], ok=True, root=tmp_path / "state" / "runtime")
    monkeypatch.setattr(S, "ROOT", log.root)
    monkeypatch.setattr(config, "USER_CONFIG", tmp_path / "none.yaml")
    digest = hashlib.sha256(PROGRAM.encode()).hexdigest()
    monkeypatch.setattr(S, "MANAGER_SOURCES", [("https://example.invalid/m", digest, "program")])
    monkeypatch.setattr(S.time, "sleep", lambda s: None)

    class Answer(io.BytesIO):
        def geturl(self):
            return log.final
    log.final, log.content = "https://example.invalid/m", PROGRAM.encode()

    def urlopen(url, timeout):
        log.downloads.append(url)
        return Answer(log.content)
    monkeypatch.setattr(S.urllib.request, "urlopen", urlopen)

    def verify(app, build, show=True):
        log.verified.append(build.name)
        return log.ok
    monkeypatch.setattr(S, "verify", verify)
    monkeypatch.setattr(S, "problems", lambda root=None, need_gb=0: [])
    cfg = config.load_yaml(config.DEFAULT_CONFIG)
    monkeypatch.setattr(config, "load", lambda *a, **k: cfg)
    log.app = SimpleNamespace(cfg=cfg, projects_dir=tmp_path / "projects", config_sources=[])
    log.go = lambda **k: S.run(yes=True, app=log.app, **k)
    log.active = lambda: (log.root / "active").read_text() if (log.root / "active").exists() else None
    log.builds = lambda: sorted(p.name for p in log.root.glob("build-*"))
    return log


def test_install_then_intact_installation_is_not_touched(box):
    assert box.go() == 0
    first, n = box.active(), len(box.downloads)
    assert first in box.builds() and n == 1
    assert box.go() == 0
    assert (box.active(), box.builds(), len(box.downloads)) == (first, [first], 1)       # only checked


def test_dry_run_writes_nothing_and_asks_nothing(box, monkeypatch):
    monkeypatch.setattr(ui, "ask_yes_no", lambda *a, **k: pytest.fail("asked"))
    assert S.run(preview=True, app=box.app) == 0
    assert not box.root.parent.exists() and box.downloads == []


def test_refusal_changes_nothing(box, monkeypatch):
    monkeypatch.setattr(ui, "ask_yes_no", lambda *a, **k: False)
    assert S.run(app=box.app) == 0
    assert not box.root.exists() and box.downloads == []


@pytest.mark.parametrize("fault", ["altered", "too large", "unprotected redirect"])
def test_unaccepted_download_is_never_run(box, monkeypatch, fault):
    if fault == "altered":
        box.content = PROGRAM.encode() + b"\n# changed"
    elif fault == "too large":
        monkeypatch.setattr(S, "MAX_DOWNLOAD", 10)
    else:
        box.final = "http://example.invalid/m"
    monkeypatch.setattr(S, "_execute", lambda *a: pytest.fail("an unaccepted program was run"))
    with pytest.raises(PipelineError):
        box.go()
    assert not (box.root / "bin" / "micromamba").exists() and box.active() is None and box.builds() == []


def test_changed_stored_installer_is_replaced(box):
    box.go()
    exe = box.root / "bin" / "micromamba"
    exe.write_text("#!/bin/sh\nexit 0\n")
    assert S.manager().read_text() == PROGRAM and len(box.downloads) == 2


@pytest.mark.parametrize("fault", ["checks fail", "installer fails", "interrupted", "disk full"])
def test_working_installation_survives_a_failed_repair(box, monkeypatch, fault):
    box.go()
    first = box.active()
    if fault == "checks fail":
        box.ok = False
    else:
        error = {"installer fails": PipelineError("x"), "interrupted": KeyboardInterrupt(),
                 "disk full": OSError(28, "No space left on device")}[fault]

        def stop(cmd, log, what):
            (cmd[cmd.index("-p") + 1]).mkdir(parents=True)
            raise error
        monkeypatch.setattr(S, "_execute", stop)
    with pytest.raises((PipelineError, KeyboardInterrupt)):
        box.go(repair=True)
    assert box.active() == first and box.builds() == [first]


def test_damaged_installation_is_replaced_and_the_previous_one_kept_once(box, monkeypatch):
    box.go()
    first = box.active()
    results = iter([False, True])
    monkeypatch.setattr(S, "verify", lambda *a, **k: next(results))
    assert box.go() == 0
    second = box.active()
    assert second != first and box.builds() == sorted([first, second])
    monkeypatch.setattr(S, "verify", lambda *a, **k: True)
    box.go(repair=True)
    assert first not in box.builds() and second in box.builds() and len(box.builds()) == 2


def test_new_release_with_other_packages_upgrades(box, monkeypatch):
    box.go()
    first = box.active()
    old = S.specification
    monkeypatch.setattr(S, "specification", lambda extras=False: {k: (p, t + "\n# newer") for k, (p, t) in
                                                                  old(extras).items()})
    assert box.go() == 0
    assert box.active() != first


def test_only_one_setup_at_a_time(box):
    box.root.mkdir(parents=True)
    with open(box.root / "setup.lock", "w") as other:
        fcntl.flock(other, fcntl.LOCK_EX)
        with pytest.raises(PipelineError, match="another setup"):
            box.go()
    assert box.downloads == []


def test_proxy_password_is_not_logged(box, monkeypatch, capsys):
    monkeypatch.setattr(secrets, "_values", {})
    monkeypatch.setenv("https_proxy", "http://worker:pass%23word99@proxy.invalid:3128")
    box.go()
    text = capsys.readouterr().out + (box.root / "setup.log").read_text()
    assert "proxy.invalid" in text and "word99" not in text


def test_failed_download_does_not_show_the_proxy_password(box, monkeypatch):
    monkeypatch.setattr(secrets, "_values", {})
    monkeypatch.setenv("https_proxy", "http://worker:expiredSecret1@proxy.invalid:3128")

    def refuse(url, timeout):
        raise S.urllib.error.URLError("Tunnel to http://worker:expiredSecret1@proxy.invalid failed: 407")
    monkeypatch.setattr(S.urllib.request, "urlopen", refuse)
    with pytest.raises(PipelineError) as e:
        box.go()
    assert "407" in e.value.cause and "expiredSecret1" not in e.value.cause + str(e.value)


def test_installer_environment_is_isolated(monkeypatch):
    for k in ("CONDA_PREFIX", "PYTHONPATH", "R_LIBS_USER", "LD_LIBRARY_PATH", "MAMBA_ROOT_PREFIX"):
        monkeypatch.setenv(k, "/other")
    monkeypatch.setenv("https_proxy", "http://p.invalid")
    env = S.clean_environment()
    assert "/other" not in env.values() and env["https_proxy"] == "http://p.invalid"


def test_managed_r_is_used_although_another_r_comes_first_on_path(box, monkeypatch, tmp_path):
    box.go()
    wrong = tmp_path / "wrong" / "Rscript"
    wrong.parent.mkdir()
    wrong.write_text("#!/bin/sh\n")
    wrong.chmod(0o755)
    monkeypatch.setenv("PATH", f"{wrong.parent}{os.pathsep}{os.environ['PATH']}")
    env = environment_manager.Environments(box.app.cfg)
    assert env.rscript() == box.root / box.active() / "envs" / "rnaseq-r" / "bin" / "Rscript"


def test_remove_deletes_only_its_own_files(box, tmp_path):
    box.go()
    project = tmp_path / "projects" / "RNAseq_a"
    project.mkdir(parents=True)
    keep = box.root / "notes of the user.txt"
    keep.write_text("mine")
    (box.root / "build-link").symlink_to(project)
    assert S.remove(box.app, preview=True) == 0 and box.active()
    assert S.remove(box.app, yes=True) == 0
    assert project.is_dir() and keep.exists() and box.active() is None and not (box.root / "bin").exists()


def test_own_conda_configuration_is_respected(box):
    box.app.cfg = {**box.app.cfg, "environment": {**box.app.cfg["environment"], "tools_env": "mine"}}
    with pytest.raises(PipelineError, match="own conda environments"):
        box.go()
    assert box.downloads == []


@pytest.mark.parametrize("case,text", [("arm", "aarch64"), ("musl", "not glibc"), ("old", "too old"),
                                       ("spaces", "spaces"), ("disk", "free disk space")])
def test_unsuitable_computers_are_named(tmp_path, monkeypatch, case, text):
    root = tmp_path / ("with space" if case == "spaces" else "x") / "runtime"
    if case == "arm":
        monkeypatch.setattr(S.platform, "machine", lambda: "aarch64")
    if case in ("musl", "old"):
        monkeypatch.setattr(S.os, "confstr", lambda k: None if case == "musl" else "glibc 2.17")
    assert any(text in x for x in S.problems(root, need_gb=10 ** 9 if case == "disk" else 0))


# ------------------------------------------------------------------ one definition of the dependencies in four places
def _names(deps):
    return {re.split(r"[ =<>!]", d)[0] for d in deps}


def test_all_dependency_definitions_agree():
    tools, r = (yaml.safe_load((PACKAGE_DIR / "envs" / f"rnaseq-{k}.yml").read_text())["dependencies"]
                for k in ("tools", "r"))
    meta = (REPO / "packaging" / "bioconda" / "bulk-rnaseq-pipeline" / "meta.yaml").read_text()
    run = re.findall(r"^    - (\S+.*)$", meta[meta.index("  run:"):meta.index("\ntest:")], re.M)
    clean = {d.replace(" ", "") for d in run}
    assert _names(run) == _names(tools) | _names(r)
    for d in tools + r:                                  # the same limits, except that conda may use any Python
        if re.search(r"[<>]", d):
            assert d.replace(" ", "") in clean, d
    assert {c for *_, c, _, _, _ in [(t[4], *t[5:]) for t in dependency_manager.TOOLS]} <= _names(tools)
    assert {p[1] for p in dependency_manager.R_PACKAGES} <= _names(r)
    for key, deps in (("tools", tools), ("r", r)):
        lines = [x for x in S.LOCKS[key].read_text().splitlines() if x.startswith("http")]
        locked = {x.split("#")[0].rsplit("/", 1)[1].rsplit("-", 2)[0]: x.split("#")[0].rsplit("-", 2)[1] for x in lines}
        assert _names(deps) <= set(locked)
        assert all(re.search(r"#sha256:[0-9a-f]{64}$", x) for x in lines)
        for d in deps:                                   # the locked version is inside the stated limits
            name, limits = re.match(r"([^=<>! ]+)(.*)", d).groups()
            for op, v in re.findall(r"(>=|<|=)([\d.]+)", limits):
                have, want = (tuple(int(n) for n in re.findall(r"\d+", s)) for s in (locked[name], v))
                assert have >= want if op == ">=" else have < want if op == "<" else have[:len(want)] == want, d


def test_every_r_package_used_by_the_scripts_is_declared():
    used = set()
    for f in (PACKAGE_DIR / "R").glob("*.R"):
        used |= set(re.findall(r"(?:library|require|requireNamespace)\(\"?([A-Za-z][\w.]+)", f.read_text()))
        used |= set(re.findall(r"\b([A-Za-z][\w.]+)::", f.read_text()))
    base = {"stats", "utils", "grDevices", "graphics", "grid", "methods", "tools", "parallel", "S4Vectors",
            "SummarizedExperiment", "BiocGenerics", "matrixStats", "BiocParallel"}      # R itself or part of DESeq2
    optional = {x.split("-", 1)[1] for x in S.EXTRA_PACKAGES}
    unknown = {u for u in used - base - {p[0] for p in dependency_manager.R_PACKAGES} if u.lower() not in optional}
    assert not unknown


def test_lock_files_and_scripts_are_in_the_wheel_definition():
    text = (REPO / "pyproject.toml").read_text()
    for f in PACKAGE_DIR.rglob("*"):
        if f.is_file() and f.suffix not in (".py", ".pyc"):
            assert f'"{f.parent.name}/*{f.suffix}"' in text, f


@pytest.mark.parametrize("stop,code", [(KeyboardInterrupt(), 130), (Terminated("SIGTERM"), 143)])
@pytest.mark.parametrize("option", ["--setup", "--remove-setup"])
def test_stopping_setup_is_explained_without_an_error_trace(monkeypatch, capsys, option, stop, code):
    def stopped(*a, **k):
        raise stop
    monkeypatch.setattr(S, "run", stopped)
    monkeypatch.setattr(S, "remove", stopped)
    monkeypatch.setattr(cli, "install_signal_handlers", lambda: None)
    assert cli.main([option, "--yes"]) == code
    out = capsys.readouterr().out
    assert "stopped" in out and f"rnaseq-pipeline {option}" in out and "Traceback" not in out


def test_help_and_version_write_nothing(tmp_path):
    env = dict(os.environ, HOME=str(tmp_path), RNASEQ_PIPELINE_HOME=str(tmp_path / "s"),
               PYTHONPATH=str(PACKAGE_DIR.parent))
    for flag in ("--help", "--version"):
        r = subprocess.run([os.sys.executable, "-m", "rnaseq_pipeline", flag], env=env, cwd="/", capture_output=True)
        assert r.returncode == 0
    assert list(tmp_path.iterdir()) == []
