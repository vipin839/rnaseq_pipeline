"""Bundles for sharing or archiving a project, with a checksum for every file.

results   counts, tables, plots, report with the files it links to, methods. Folder names of this computer, access keys and email addresses are
          removed from the text files. Not enough to repeat the analysis; the bundle says what else is needed.
project   everything the project folder holds, so it can be opened and validated elsewhere. Reads and reference files,
          which are only linked, are added on request (include=...).

The project itself is only read. `verify` checks a bundle without unpacking it.
"""
import hashlib
import html
import json
import os
import pwd
import re
import stat
import zipfile
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath
from urllib.parse import unquote

from . import PipelineError, __version__
from .secrets import scrub

RESULTS = ("counts", "results", "reports", "pipeline_manifest", "qc/multiqc_raw", "qc/multiqc_trimmed",
           "qc/multiqc_alignment", "qc/assessment", "alignment/reports")
RESULT_FILES = ("README.txt", "results_index.json", "sample_map.tsv", "config/project_config.yaml")
TEXT = {".txt", ".tsv", ".csv", ".json", ".yaml", ".yml", ".html", ".log", ".summary", ".jsonl", ".md"}
IMAGES = {".png", ".pdf", ".svg"}
PACKED = {".gz", ".bam", ".png", ".zip", ".rds", ".ht2", ".sra"}
SKIPPED = {".lock"}
LIST = "SHA256SUMS"


def _cleaner(project):
    homes = {str(Path.home()), pwd.getpwuid(os.getuid()).pw_dir}
    outside = {str(Path(x).parent) for r in project.samples.values() for x in (r.get("original") or {}).values() if x}
    store = (project.state.get("reference") or {}).get("store")
    names = {**dict.fromkeys(homes, "~"), str(project.root.parent): "<projects>", **dict.fromkeys(outside, "<reads>"),
             **({str(Path(store).parent): "<references>"} if store else {}), str(project.root): "<project>"}
    hide = []
    for folder, label in sorted(names.items(), key=lambda x: -len(x[0])):
        deep, name = folder.count("/") > 1, re.escape(folder.strip("/"))
        if name:         # "/data" is also a part of other paths; MultiQC writes longer ones without the first slash
            hide.append((re.compile(rf"/{name}|(?<![\w/.~>-]){name}(?![\w.-])" if deep else
                                    rf"(?<![\w.~>-])/{name}(?![\w.-])"), label))
    users = "|".join(re.escape(Path(x).name) for x in homes if Path(x).name)

    def clean(text):
        text = scrub(text)
        for folder, label in hide:
            text = folder.sub(label, text)
        return re.sub(rf"/?\b(home|Users|mnt/[a-z]/Users)/({users})(?=[/\s\"'<]|$)", "~", text) if users else text
    return clean


def _linked(project):
    """The files of the project that the report links to, so that the report also works in the bundle."""
    page = project.root / "reports" / "final_pipeline_report.html"
    for link in sorted(set(re.findall(r"(?:href|src)=['\"]([^'\"#:]+)", page.read_text(errors="replace")))) if page.is_file() else ():
        f = Path(os.path.normpath(page.parent / unquote(html.unescape(link))))
        if f.is_relative_to(project.root) and f.is_file() and not f.is_symlink() and f.suffix in TEXT | IMAGES:
            yield str(f.relative_to(project.root)), f


def contents(project, kind, include=()):
    """[(name in the bundle, file)] and what was left out, in words."""
    root, files, left, binary = project.root, [], [], []
    if kind == "results":
        for d in RESULTS:
            for f in sorted((root / d).rglob("*")):
                if f.is_file() and not f.is_symlink():
                    # other kinds of files (MultiQC's .parquet, R's .rds) cannot be searched for private folder names
                    (files if f.suffix in TEXT | IMAGES else binary).append((str(f.relative_to(root)), f))
        files += [(n, root / n) for n in RESULT_FILES if (root / n).is_file()]
        files += [x for x in _linked(project) if x not in files]
        left.append("the reads, the aligned reads (BAM) and the reference genome and annotation; all three are needed "
                    "to repeat the analysis (see pipeline_manifest/manifest.json for their names and checksums)")
        if binary:
            left.append(f"{len(binary)} file(s) in program-specific formats that may hold folder names of this computer, "
                        f"for example {binary[0][0]}")
        return files, left
    links = 0
    for d, dirs, names in os.walk(root):
        dirs[:] = sorted(x for x in dirs if not (Path(d) / x).is_symlink())
        for n in sorted(names):
            f = Path(d) / n
            rel = str(f.relative_to(root))
            if n in SKIPPED or n.endswith((".tmp", ".part", ".partial")) or rel.startswith("temp/"):
                continue
            if f.is_symlink():
                wanted = "reads" if rel.startswith("data/") else "reference"
                if wanted not in include or not f.is_file():
                    links += 1
                    continue
            if f.is_file():
                files.append((rel, f))
    if links:
        left.append(f"{links} linked file(s) outside the project (reads or reference); without them the results can be "
                    "read and checked, but not made again")
    if "reference" in include:
        store = (project.state.get("reference") or {}).get("store")
        for f in sorted(Path(store).rglob("*")) if store and Path(store).is_dir() else []:
            if f.is_file():                # a genome linked into the store is added with its content
                files.append((f"external/reference/{f.relative_to(store)}", f))
    return files, left


def size(files):
    return sum(f.stat().st_size for _, f in files)


def write(project, target, kind="results", include=()):
    """Write the bundle; it appears under its name only when it is complete. Returns (path, files, left out)."""
    target = Path(target).expanduser().resolve()
    if target.is_dir():
        target = target / f"{project.root.name}_{kind}_{datetime.now():%Y%m%d}.zip"
    if target.suffix != ".zip":
        raise PipelineError("the name of a bundle must end in .zip")
    if target.exists():
        raise PipelineError(f"{target} exists already; it is not overwritten", remedy="choose another name")
    if target.is_relative_to(project.root):
        raise PipelineError("choose a place outside the project folder for the bundle")
    files, left = contents(project, kind, include)
    if not files:
        raise PipelineError("there is nothing to export yet")
    clean = _cleaner(project)
    store = (project.state.get("reference") or {}).get("store")
    about = {"format": 1, "kind": kind, "project": project.name, "made_at": datetime.now(timezone.utc).isoformat(
        timespec="seconds"), "pipeline_version": __version__, "not_included": left, "files": len(files)}
    if kind == "project" and "reference" in include and store:
        about["reference_was_at"] = store
        about["to_use_the_reference"] = (f"rnaseq-pipeline --project FOLDER --relink '{store}' "
                                         "FOLDER/external/reference")
    part = target.with_name(f".{target.name}.{os.getpid()}.part")
    sums = []
    try:
        with zipfile.ZipFile(part, "x", zipfile.ZIP_DEFLATED, allowZip64=True) as z:
            for name, f in [*files, ("ABOUT_THIS_BUNDLE.json", None)]:
                h = hashlib.sha256()
                info = zipfile.ZipInfo(name, date_time=datetime.now().timetuple()[:6])
                info.external_attr = 0o644 << 16
                info.compress_type = zipfile.ZIP_STORED if Path(name).suffix in PACKED else zipfile.ZIP_DEFLATED
                if f is None or (kind == "results" and f.suffix in TEXT):
                    data = (json.dumps(about, indent=2) if f is None else
                            clean(f.read_text(encoding="utf-8", errors="replace"))).encode()
                    h.update(data)
                    z.writestr(info, data)
                else:
                    with open(f, "rb") as src, z.open(info, "w", force_zip64=True) as dst:
                        for chunk in iter(lambda: src.read(1 << 20), b""):
                            h.update(chunk)
                            dst.write(chunk)
                sums.append(f"{h.hexdigest()}  {name}\n")
            z.writestr(LIST, "".join(sums))
        problems = verify(part)
        if problems:
            raise PipelineError("the bundle could not be read back correctly: " + "; ".join(problems[:3]))
        os.replace(part, target)
    finally:
        part.unlink(missing_ok=True)
    return target, files, left


def verify(path):
    """Problems of a bundle (or of the folder it was unpacked into); [] if every file is as it was exported."""
    path = Path(path)
    if path.is_dir():
        try:
            wanted = dict(reversed(x.split("  ", 1)) for x in (path / LIST).read_text().splitlines())
        except (OSError, ValueError):
            return [f"{LIST} is missing or damaged"]
        out = []
        for name, sha in wanted.items():
            f = path / name
            if not _safe(name):
                out.append(f"unsafe name: {name}")
            elif not f.is_file():
                out.append(f"missing: {name}")
            else:
                h = hashlib.sha256()
                with open(f, "rb") as fh:
                    for chunk in iter(lambda: fh.read(1 << 20), b""):
                        h.update(chunk)
                if h.hexdigest() != sha:
                    out.append(f"changed: {name}")
        return out
    out = []
    try:
        with zipfile.ZipFile(path) as z:
            infos = z.infolist()
            names = [i.filename for i in infos]
            out += [f"unsafe name: {i.filename}" for i in infos
                    if not _safe(i.filename) or stat.S_ISLNK(i.external_attr >> 16)]
            out += [f"listed twice: {n}" for n in {n for n in names if names.count(n) > 1}]
            if out:
                return out
            wanted = dict(reversed(x.split("  ", 1)) for x in z.read(LIST).decode().splitlines())
            out += [f"missing: {n}" for n in wanted if n not in names]
            out += [f"not listed: {n}" for n in names if n not in wanted and n != LIST]
            for name in set(names) & set(wanted):
                h = hashlib.sha256()
                with z.open(name) as fh:
                    for chunk in iter(lambda: fh.read(1 << 20), b""):
                        h.update(chunk)
                if h.hexdigest() != wanted[name]:
                    out.append(f"changed: {name}")
    except (OSError, zipfile.BadZipFile, KeyError, ValueError, EOFError) as e:
        out.append(f"not a complete bundle: {e}")
    return out


def _safe(name):
    p = PurePosixPath(name)
    return bool(name) and not p.is_absolute() and ".." not in p.parts and "\\" not in name and "\0" not in name \
        and not re.match(r"^[A-Za-z]:", name)
