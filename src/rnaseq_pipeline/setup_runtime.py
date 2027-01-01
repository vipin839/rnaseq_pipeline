"""Installs, checks, repairs, upgrades and removes the scientific programs this pipeline needs (`--setup`).

Everything is placed below <user state folder>/runtime and belongs to this pipeline only: no administrator rights, no
change to an existing conda installation, shell start-up file or system package.

    setup.lock        one setup at a time
    bin/micromamba    the package installer (pinned version, checksum compared before it is run)
    cache/            downloaded packages, reused by a repair
    build-<id>/       one complete installation; never moved after it was built
    active            name of the installation in use; replaced in one step after every check has passed

An installation that worked stays in use until a new one has passed all checks. An interrupted or failed setup leaves it
untouched, and running setup again is safe.
"""
import contextlib
import fcntl
import hashlib
import io
import json
import os
import platform
import re
import shutil
import signal
import subprocess
import sys
import tarfile
import tempfile
import threading
import time
import urllib.error
import urllib.request
from datetime import datetime
from pathlib import Path
from urllib.parse import urlsplit

import yaml

from . import PACKAGE_DIR, USER_STATE_DIR, PipelineError, __version__, config, doctor, environment_manager, secrets
from . import system_check, ui
from .evidence import write_json, write_text

ROOT = USER_STATE_DIR / "runtime"
MANAGER_VERSION = "2.10.0"
# The same released program from two servers. The digests are those of the files as published; the first is also
# given by the publisher (micromamba-linux-64.sha256), the second by the conda-forge channel.
MANAGER_SOURCES = [
    ("https://github.com/mamba-org/micromamba-releases/releases/download/2.10.0-1/micromamba-linux-64",
     "73ffc9f5294c552c6abf3c647a014e3076a19e6dccd01286302e923a1cba9d1d", "program"),
    ("https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.10.0-1.tar.bz2",
     "ac4e93e4e20c41525042e7c789efc6a3a615a954dfed52afebe83ddafe4199ad", "archive"),
]
MAX_DOWNLOAD = 64 * 1024 * 1024
MIN_GLIBC = (2, 28)
CORE_GB, EXTRA_GB = 9, 4          # free space asked for: measured use plus room for unpacking
LOCKS = {k: PACKAGE_DIR / "envs" / f"lock-linux-64-{k}.txt" for k in ("tools", "r")}
EXTRA_PACKAGES = ("bioconductor-clusterprofiler", "bioconductor-annotationdbi", "bioconductor-reactomepa")
PROGRAMS = ("fastqc java multiqc fastp hisat2 hisat2-build hisat2-inspect hisat2_extract_splice_sites.py "
            "hisat2_extract_exons.py samtools stringtie featureCounts prefetch fasterq-dump fastq-dump vdb-validate "
            "pigz gzip curl infer_experiment.py").split()


# ------------------------------------------------------------------------------------------------ what is installed

def active(cfg):
    """Folder of the installation in use, or None. A configured environment of the user always takes precedence."""
    try:
        key = (ROOT / "active").read_text(encoding="utf-8").strip()
    except OSError:
        return None
    if not re.fullmatch(r"build-[A-Za-z0-9_]+", key):
        raise PipelineError(f"the installation record is damaged: {ROOT / 'active'}",
                            remedy="run: rnaseq-pipeline --setup --yes")
    if config.load().get("environment") != cfg.get("environment") or not (ROOT / key).is_dir():
        return None
    return ROOT / key


def record(build):
    try:
        data = json.loads((Path(build) / "runtime.json").read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, ValueError):
        return {}


def catalogue_mappings():
    cat = config.load_catalog()
    return sorted({"bioconductor-" + v["bioc_orgdb"].lower() for v in cat["organisms"].values() if v.get("bioc_orgdb")})


def specification(extras=False):
    """{environment: (file for the installer, text that identifies the content)}"""
    out = {}
    for key in ("tools", "r"):
        shipped, changes = environment_manager.env_file(key)
        if changes or (key == "r" and extras):
            spec = yaml.safe_load(Path(shipped).read_text(encoding="utf-8"))
            if key == "r" and extras:
                spec["dependencies"] += [*EXTRA_PACKAGES, *catalogue_mappings()]
            out[key] = None, yaml.safe_dump(spec, sort_keys=False)
        else:
            out[key] = LOCKS[key], LOCKS[key].read_text(encoding="utf-8")
    return out


def identity(spec):
    return hashlib.sha256(json.dumps({k: v[1] for k, v in spec.items()}, sort_keys=True).encode()).hexdigest()


# ------------------------------------------------------------------------------------------------ this computer

def problems(root=None, need_gb=CORE_GB):
    """Reasons why the programs cannot be installed on this computer."""
    root = Path(root or ROOT)
    out = []
    if platform.system() != "Linux" or platform.machine() != "x86_64":
        out.append(f"needs 64-bit Intel/AMD Linux (or WSL2 on Windows); this is {platform.system()} "
                   f"{platform.machine()}")
        return out
    libc = os.confstr("CS_GNU_LIBC_VERSION") if "CS_GNU_LIBC_VERSION" in os.confstr_names else None
    found = tuple(int(x) for x in re.findall(r"\d+", libc or "")[:2])
    if not found:
        out.append("the C library of this Linux is not glibc (Alpine and similar systems are not supported)")
    elif found < MIN_GLIBC:
        out.append(f"this Linux is too old: glibc {'.'.join(map(str, found))}, at least "
                   f"{'.'.join(map(str, MIN_GLIBC))} is needed (Ubuntu 20.04, Debian 11, RHEL 8 or newer)")
    if re.search(r"[^A-Za-z0-9_./+@,=-]", str(root)) or len(str(root)) > 120:
        out.append(f"the programs cannot be installed in a folder with spaces, special characters or a very long "
                   f"path: {root}; choose another one: RNASEQ_PIPELINE_HOME=/short/path rnaseq-pipeline --setup")
    probe = root
    while not probe.exists():
        probe = probe.parent
    if not os.access(probe, os.W_OK):
        out.append(f"no permission to write to {probe}")
    free = shutil.disk_usage(probe).free / 1024 ** 3
    if free < need_gb:
        out.append(f"not enough free disk space at {probe}: {free:.1f} GB, about {need_gb} GB are needed")
    kind = system_check.mount_for(probe)[1]
    if kind in ("vfat", "msdos", "fat", "exfat", "9p", "drvfs", "fuseblk"):
        out.append(f"{probe} is on a {kind} drive, which cannot hold programs; use a folder on the Linux drive")
    return out


def clean_environment():
    """The caller's environment without anything that could redirect the installer or the programs it runs."""
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("CONDA", "MAMBA", "_CE_", "PYTHON", "R_", "LD_", "JAVA_", "PERL"))}
    env.update(PYTHONNOUSERSITE="1", LC_ALL="C.UTF-8")
    return env


def _hide_proxy_passwords():
    for k, v in os.environ.items():
        if k.lower().endswith("_proxy"):
            with contextlib.suppress(ValueError):
                for part in (urlsplit(v).password, urlsplit(v).username):
                    secrets.register(part)


# ------------------------------------------------------------------------------------------------ installer program

def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _download(url, digest, attempts=3):
    """The content of url, only if it has the expected SHA-256."""
    last = None
    for attempt in range(attempts):
        if attempt:
            time.sleep(2 ** attempt)
        try:
            with urllib.request.urlopen(url, timeout=60) as stream:
                if urlsplit(stream.geturl()).scheme != "https":
                    raise PipelineError("the download was redirected to an unprotected address")
                data = stream.read(MAX_DOWNLOAD + 1)
        except (OSError, urllib.error.URLError) as e:
            last = secrets.scrub(str(getattr(e, "reason", None) or e))
            continue
        if len(data) > MAX_DOWNLOAD:
            last = "the file is larger than expected"
        elif hashlib.sha256(data).hexdigest() != digest:
            last = "the checksum of the file differs from the published one (incomplete or altered download)"
        else:
            return data
    raise PipelineError(f"could not download {url}", cause=last)


def manager():
    """The installer program; downloaded only if the stored one is not exactly the accepted one."""
    dest, note = ROOT / "bin" / "micromamba", ROOT / "bin" / "micromamba.json"
    known = {}
    with contextlib.suppress(OSError, ValueError):
        known = json.loads(note.read_text(encoding="utf-8"))
    if dest.is_file() and not dest.is_symlink() and known.get("version") == MANAGER_VERSION \
            and known.get("source_sha256") in {d for _, d, _ in MANAGER_SOURCES} \
            and _sha256(dest) == known.get("sha256"):
        return dest
    failures = []
    for url, digest, kind in MANAGER_SOURCES:
        try:
            data = _download(url, digest)
            if kind == "archive":
                with tarfile.open(fileobj=io.BytesIO(data), mode="r:bz2") as tar:
                    member = tar.getmember("bin/micromamba")
                    if not member.isfile() or member.size > MAX_DOWNLOAD:
                        raise PipelineError(f"unexpected content in {url}")
                    data = tar.extractfile(member).read()
            break
        except (PipelineError, tarfile.TarError, KeyError) as e:
            failures.append(f"{e}" + (f" — {e.cause}" if getattr(e, "cause", None) else ""))
    else:
        raise PipelineError("the package installer could not be downloaded", cause="\n".join(failures),
                            remedy="check the internet connection and, if you use one, the proxy settings "
                                   "(https_proxy), then run setup again")
    dest.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=dest.parent)
    try:
        with os.fdopen(fd, "wb") as f:
            f.write(data)
        os.chmod(tmp, 0o700)
        os.replace(tmp, dest)
    finally:
        Path(tmp).unlink(missing_ok=True)
    write_json(note, {"version": MANAGER_VERSION, "source": url, "source_sha256": digest,
                      "sha256": hashlib.sha256(data).hexdigest()})
    return dest


def _execute(cmd, log, what):
    """Run the installer; its output goes to the log, progress (disk space used so far) to the screen."""
    start, free = time.monotonic(), shutil.disk_usage(ROOT).free
    ui.running(f"{what} ...")
    p = subprocess.Popen([str(c) for c in cmd], stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True, errors="replace", env=clean_environment(),
                         start_new_session=True)
    tail = []

    def read():
        with open(log, "a", encoding="utf-8") as f:
            f.write(f"\n### {datetime.now().isoformat(timespec='seconds')}  {secrets.scrub(' '.join(map(str, cmd)))}\n")
            for line in p.stdout:
                line = secrets.scrub(line)
                f.write(line)
                if line.strip():
                    tail.append(line.strip())
                    del tail[:-6]

    reader = threading.Thread(target=read, daemon=True)
    reader.start()
    try:
        while True:
            try:
                p.wait(timeout=20)
                break
            except subprocess.TimeoutExpired:
                used = max(0, free - shutil.disk_usage(ROOT).free) / 1024 ** 3
                ui.info(f"still working: {int(time.monotonic() - start)} s, about {used:.1f} GB written")
    except BaseException:
        with contextlib.suppress(ProcessLookupError):
            os.killpg(p.pid, signal.SIGTERM)
            try:
                p.wait(timeout=10)
            except subprocess.TimeoutExpired:
                os.killpg(p.pid, signal.SIGKILL)
        raise
    reader.join(timeout=10)
    if p.returncode:
        raise PipelineError(f"{what} failed", cause="\n".join(tail), stage="setup",
                            remedy=f"details: {log}. Check the internet connection and free disk space, then run setup "
                                   "again; packages already downloaded are used again")


# ------------------------------------------------------------------------------------------------ checking

def environments(app, build):
    env = environment_manager.Environments(app.cfg)
    env.use(build)
    return env


def verify(app, build, show=True):
    """True if every program and R package of this installation really works. Needs no internet connection."""
    env = environments(app, build)
    tools = env.bin_dir("tools")
    missing = [t for t in PROGRAMS if not tools or not os.access(tools / t, os.X_OK)]
    if not env.rscript():
        missing.append("Rscript")
    if missing:
        ui.warn(f"missing in this installation: {', '.join(missing[:8])}")
        return False
    env.activate()
    extras = bool(record(build).get("extras"))
    report = doctor.run(app.cfg, env, app.projects_dir, app.config_sources, network=False, installation_only=True,
                        extras=[x[len("bioconductor-"):] for x in (*EXTRA_PACKAGES, *catalogue_mappings())]
                        if extras else ())
    bad = [r for r in report.rows if r[2] == doctor.FAIL]
    if show:
        for area, item, _, detail, _ in bad:
            ui.failed(f"{area}: {item} — {detail}")
        ui.ok(f"{len(report.rows) - len(bad)} of {len(report.rows)} checks passed")
    return not bad


# ------------------------------------------------------------------------------------------------ actions

@contextlib.contextmanager
def setup_lock():
    ROOT.mkdir(parents=True, exist_ok=True)
    with open(ROOT / "setup.lock", "a+", encoding="utf-8") as fh:
        try:
            fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise PipelineError("another setup is running for this user",
                                remedy="wait until it has finished, then run setup again") from None
        yield


def _folder_size(path):
    seen, total = set(), 0
    for d, _, files in os.walk(path):
        for n in files:
            st = os.lstat(os.path.join(d, n))
            if (st.st_dev, st.st_ino) not in seen:
                seen.add((st.st_dev, st.st_ino))
                total += st.st_size
    return total / 1024 ** 3


def _discard(build):
    """Delete an installation made by this module, and nothing else."""
    build = Path(build)
    if build.parent == ROOT and re.fullmatch(r"build-[A-Za-z0-9_]+", build.name) and not build.is_symlink():
        shutil.rmtree(build, ignore_errors=True)


def launch_command():
    if shutil.which("rnaseq-pipeline"):
        return "rnaseq-pipeline"
    linked = Path.home() / ".local" / "bin" / "rnaseq-pipeline"
    own = Path(sys.argv[0])
    if own.name in ("rnaseq-pipeline", "rnaseq_pipeline") and own.is_file():
        return str(linked if linked.exists() and linked.resolve() == own.resolve() else own.absolute())
    return f"{sys.executable} -m rnaseq_pipeline"


def describe(app, extras, current):
    lines = [("Installed in", ROOT), ("Changes elsewhere", "none (no administrator rights, no shell or conda changes)"),
             ("Programs", "FastQC, MultiQC, fastp, HISAT2, samtools, StringTie2, featureCounts, RSeQC, SRA Toolkit"),
             ("Statistics", "R with DESeq2, apeglm, EnhancedVolcano and the plotting packages"
              + (", clusterProfiler, ReactomePA and gene annotation of all supported organisms" if extras else "")),
             ("Download", f"about {1.3 + (1.5 if extras else 0):.1f} GB"),
             ("Free disk space needed", f"about {CORE_GB + (EXTRA_GB if extras else 0)} GB"),
             ("Not included", "genomes and research data are never downloaded by setup"),
             ("At present", "nothing installed yet" if not current else
              f"installed {record(current).get('completed_at', '')[:10]} by version "
              f"{record(current).get('pipeline_version', 'unknown')}")]
    ui.kv(lines)


def run(preview=False, yes=False, app=None, extras=None, offline=False, repair=False):
    """Install, or confirm that the installation is intact. Returns an exit code."""
    ui.header("SETUP", "installs the scientific programs for this user")
    _hide_proxy_passwords()
    if config.load().get("environment") != app.cfg.get("environment") or \
            app.cfg.get("environment") != config.load_yaml(config.DEFAULT_CONFIG).get("environment"):
        raise PipelineError("your configuration names its own conda environments, so setup does not install others",
                            remedy="use main menu 4 to add missing programs to them, or remove the 'environment' "
                                   f"section from {config.USER_CONFIG} and run setup again")
    current = active(app.cfg)
    if extras is None:
        extras = bool(record(current).get("extras")) if current else False
    describe(app, extras, current)
    bad = problems(need_gb=0 if current and not repair else CORE_GB + (EXTRA_GB if extras else 0))
    if bad:
        for x in bad:
            ui.error(x)
        return 1
    if preview:
        spec = specification(extras)
        for key, (path, text) in spec.items():
            print(f"  {key}: {path or 'solved for this computer'} "
                  f"({sum(1 for x in text.splitlines() if x.startswith(('http', '- ')))} packages listed)")
        ui.info("nothing was downloaded or changed (--dry-run)")
        return 0
    if not yes and not ui.ask_yes_no("Install (or check) these programs now?", default=True):
        ui.info("nothing was changed")
        return 0
    with setup_lock():
        try:
            return _install(app, extras, offline, repair)
        except (OSError, tarfile.TarError) as e:
            raise PipelineError(f"setup stopped: {secrets.scrub(str(e))}", stage="setup",
                                remedy="check free disk space and permissions, then run setup again; an earlier "
                                       "working installation stays in use") from e


def _install(app, extras, offline, repair):
    current = active(app.cfg)
    spec = specification(extras)
    want = identity(spec)
    if current and not repair and record(current).get("identity") == want:
        ui.info("checking the present installation")
        if verify(app, current):
            _done(app, current, "the installation is intact; nothing was downloaded")
            return 0
        ui.warn("the present installation is damaged; a new one is made")
    elif current:
        ui.info("a new installation is made; the present one stays in use until the new one has passed all checks")
    bad = problems(need_gb=CORE_GB + (EXTRA_GB if extras else 0))
    if bad:
        raise PipelineError(bad[0])
    log = ROOT / "setup.log"
    exe = manager()
    build = ROOT / f"build-{datetime.now():%Y%m%d}_{os.urandom(4).hex()}"
    build.mkdir()
    write_json(build / "runtime.json", {"pipeline_version": __version__, "status": "incomplete"})
    try:
        for key, label in (("tools", "Installing the sequencing programs"), ("r", "Installing R and DESeq2")):
            path, text = spec[key]
            source = write_text(build / (f"{key}.txt" if path else f"{key}.yml"), text)
            cmd = [exe, "create", "-y", "--no-rc", "-r", ROOT / "cache", "-p", build / "envs" / f"rnaseq-{key}",
                   "--strict-channel-priority", "-f", source]
            _execute([*cmd, "--offline"] if offline else cmd, log, label)
        write_json(build / "runtime.json", {
            "status": "built", "pipeline_version": __version__, "identity": want, "extras": bool(extras),
            "locked": all(p for p, _ in spec.values()), "manager": MANAGER_VERSION,
            "completed_at": datetime.now().isoformat(timespec="seconds"),
            "packages": {k: environment_manager.installed_packages(build / "envs" / f"rnaseq-{k}") for k in spec}})
        ui.info("checking every program with a small test analysis")
        if not verify(app, build):
            raise PipelineError("the new installation did not pass its checks", stage="setup",
                                cause="see the failed checks above",
                                remedy=f"run setup again; if it fails in the same way, send {log} with your report. "
                                       + ("The earlier installation stays in use." if current else ""))
    except BaseException:
        _discard(build)
        raise
    write_text(ROOT / "active", build.name)
    for old in ROOT.glob("build-*"):          # the one used until now is kept: an analysis may still be running with it
        if old not in (build, current):
            _discard(old)
    _done(app, build, "all programs are installed and passed their checks")
    return 0


def _done(app, build, message):
    ui.ok(message)
    packages = record(build).get("packages") or {}
    shown = [(n, (packages.get(k) or {}).get(n)) for k, n in (
        ("tools", "fastqc"), ("tools", "fastp"), ("tools", "hisat2"), ("tools", "samtools"), ("tools", "stringtie"),
        ("tools", "subread"), ("tools", "sra-tools"), ("r", "r-base"), ("r", "bioconductor-deseq2"))]
    ui.info("versions: " + ", ".join(f"{n.replace('bioconductor-deseq2', 'DESeq2').replace('r-base', 'R')} {v}"
                                     for n, v in shown if v))
    ui.info(f"start the program with: {launch_command()}")


def remove(app, yes=False, preview=False):
    """Delete the managed installation. Projects, references and settings are not touched."""
    ui.header("REMOVE THE INSTALLED PROGRAMS")
    if ROOT.is_symlink() or not ROOT.is_dir():
        ui.info("nothing to remove: setup has not installed anything for this user")
        return 0
    with setup_lock():
        owned = [p for p in (ROOT / "active", ROOT / "bin", ROOT / "cache", ROOT / "setup.log", *ROOT.glob("build-*"))
                 if p.exists() and not p.is_symlink()]
        ui.kv([("Folder", ROOT), ("Size", f"{_folder_size(ROOT):.1f} GB"),
               ("Kept", "projects, reference genomes, settings, this program itself")])
        if preview:
            ui.info("nothing was removed (--dry-run)")
            return 0
        if not yes and not ui.ask_yes_no("Remove these programs?", default=False):
            ui.info("nothing was removed")
            return 0
        for p in owned:                       # 'active' first: a half-removed installation is never used
            shutil.rmtree(p) if p.is_dir() else p.unlink()
        ui.ok("removed; install again at any time with: rnaseq-pipeline --setup")
    return 0
