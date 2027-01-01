"""Repair the links of a project whose external files (raw reads, reference store) were moved.

A project stores everything it makes below its own folder, with relative paths, so the folder itself can be moved
freely. Files outside it are recorded with their full path. When those were moved, `plan` shows which records would
change and compares every file at the new place with the recorded checksum; `apply` changes the records only if every
one is identical. The previous records are kept in <project>/superseded/, and put back if anything goes wrong.
"""
import json
import os
import shutil
import uuid
from datetime import datetime
from pathlib import Path

from . import PipelineError
from . import config as C
from .evidence import digest, write_json

SAME, DIFFERENT, MISSING, UNKNOWN = "identical", "DIFFERENT CONTENT", "NOT FOUND", "no recorded checksum"


def _absolute(folder):
    return os.path.abspath(os.path.expanduser(str(folder)))


def _moved(text, old, new):
    """The new location if text is a path at or below `old`, else None."""
    if text == old or text.startswith(old.rstrip("/") + "/"):
        return new.rstrip("/") + text[len(old.rstrip("/")):]
    return None


def _replace(value, old, new):
    if isinstance(value, dict):
        return {k: _replace(v, old, new) for k, v in value.items()}
    if isinstance(value, list):
        return [_replace(v, old, new) for v in value]
    return (_moved(value, old, new) or value) if isinstance(value, str) else value


def _strings(value):
    if isinstance(value, dict):
        for v in value.values():
            yield from _strings(v)
    elif isinstance(value, list):
        for v in value:
            yield from _strings(v)
    elif isinstance(value, str):
        yield value


def _record_files(project):
    """Checkpoints and per-sample records; only their output paths are locations, the rest describes content."""
    d = project.path("checkpoints")
    return [f for f in [*sorted(d.glob("*.json")), *sorted(d.glob("samples/*/*.json"))] if ".invalid." not in f.name]


def _read(f):
    try:
        data = json.loads(f.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, ValueError):
        return {}


def _links(project):
    for top in ("data", "reference"):
        for folder, _, names in os.walk(project.path(top)):
            for f in (Path(folder) / n for n in names):
                if f.is_symlink():
                    yield f


def recorded_checksums(project):
    """{path as recorded (relative to the project, or absolute): SHA-256}"""
    known = {}
    for f in _record_files(project):
        for o in _read(f).get("outputs") or []:
            if isinstance(o, dict) and o.get("sha256"):
                known[str(project.abs(o["path"]))] = o["sha256"]
    for rec in (_read(project.path("pipeline_manifest", "manifest.json")).get("input_files") or {}).values():
        for mate in ("r1", "r2"):
            info = (rec or {}).get(mate) or {}
            if info.get("sha256"):
                known.setdefault(str(project.abs(info["path"])), info["sha256"])
                known.setdefault(info.get("resolved"), info["sha256"])
    return known


def plan(project, old, new):
    """[(old path, new path, status)] of every file a relink from folder `old` to folder `new` would touch."""
    old, new = _absolute(old), _absolute(new)
    if old == new:
        raise PipelineError("the old and the new folder are the same")
    known = recorded_checksums(project)
    wanted = {}
    for f in _links(project):
        target = os.readlink(f)
        if _moved(target, old, new):
            wanted[target] = known.get(str(f)) or known.get(target)
    for f in _record_files(project):
        for o in _read(f).get("outputs") or []:
            if isinstance(o, dict) and _moved(str(o.get("path")), old, new):
                wanted[o["path"]] = o.get("sha256") or wanted.get(o["path"])
    for text in _strings(project.state):
        if _moved(text, old, new) and text not in wanted:
            wanted[text] = known.get(text)
    rows = []
    for path, sha in sorted(wanted.items()):
        target = Path(_moved(path, old, new))
        if target.is_dir():
            status = SAME if any(o.startswith(path + "/") for o in wanted) else UNKNOWN
        elif not target.is_file():
            # an index is recorded by the common beginning of its file names, not by a file
            covered = any(o.startswith(path + ".") for o in wanted)
            status = SAME if covered else MISSING
        elif sha is None:
            status = UNKNOWN
        else:
            status = SAME if digest(target) == sha else DIFFERENT
        rows.append((path, str(target), status))
    return rows


def apply(project, old, new, accept_unknown=False):
    """Change the recorded locations (needs the project lock). Returns the folder with the previous records."""
    rows = plan(project, old, new)
    if not rows:
        raise PipelineError(f"nothing in this project refers to {_absolute(old)}",
                            remedy="run --validate-project to see the recorded paths of missing files")
    refused = [r for r in rows if r[2] in (DIFFERENT, MISSING) or (r[2] == UNKNOWN and not accept_unknown)]
    if refused:
        raise PipelineError(f"{len(refused)} of {len(rows)} file(s) at the new location cannot be confirmed as the "
                            "same file; nothing was changed",
                            cause="\n".join(f"{b}: {s}" for _, b, s in refused[:10]),
                            remedy="restore the original files there, or resume the project so that the affected "
                                   "steps are run again")
    old, new = _absolute(old), _absolute(new)
    backup = project.path("superseded", f"{datetime.now():%Y%m%dT%H%M%S}-{uuid.uuid4().hex[:6]}-relink")
    changed = []
    records = [project.state_file, project.config_path, *_record_files(project)]
    for f in records:
        if f.exists():
            dest = backup / project.rel(f)
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(f, dest)
    links = [(f, os.readlink(f)) for f in _links(project) if _moved(os.readlink(f), old, new)]
    write_json(backup / "links.json", {project.rel(f): t for f, t in links})
    try:
        for f, target in links:
            changed.append((f, target))
            _point(f, _moved(target, old, new))
        for f in _record_files(project):
            data = _read(f)
            outs = _replace(data.get("outputs"), old, new)
            if outs != data.get("outputs"):
                write_json(f, {**data, "outputs": outs})
        if project.config_path.exists():
            cfg = C.load_yaml(project.config_path)
            if _replace(cfg, old, new) != cfg:
                project.save_config(_replace(cfg, old, new))
        project.state = _replace(project.state, old, new)
        project.log_event(f"moved files linked again: {old} -> {new} ({len(rows)} checked)")
    except BaseException:
        for f, target in changed:
            _point(f, target)
        for f in records:
            if (backup / project.rel(f)).exists():
                shutil.copy2(backup / project.rel(f), f)
        project.reload()
        raise
    return backup


def _point(link, target):
    tmp = link.with_name(f".{link.name}.{os.getpid()}.tmp")
    tmp.unlink(missing_ok=True)
    tmp.symlink_to(target)
    os.replace(tmp, link)
