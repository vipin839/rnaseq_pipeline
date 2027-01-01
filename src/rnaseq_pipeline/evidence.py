"""Content evidence: what a file held when it was accepted, and what an output was made from.

`digest` gives the full SHA-256 of a file. Within one process an unchanged file version is read only once (keyed by
device, inode, size, mtime and ctime, so an edit that restores the modification time is still noticed).

`SampleEvidence` records, per sample and step, the request an output answers (input digests, options, tool versions)
together with the digests of the outputs. An output is reused only if the present request is identical and every
output still has the recorded content. That a file exists, or is structurally valid, never proves either.
"""
import hashlib
import json
import os
import time
from pathlib import Path

SCHEMA = 1
_RACY_NS = 200_000_000      # a file changed this recently could change again without a visible ctime step
_cache = {}


def _signature(st):
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns


def digest(path):
    """Full SHA-256 of the file's content (symlinks are followed)."""
    real = os.path.realpath(path)
    with open(real, "rb") as f:
        sig = _signature(os.fstat(f.fileno()))
        hit = _cache.get(real)
        if hit and hit[0] == sig:
            return hit[1]
        started = time.time_ns()
        h = hashlib.sha256()
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
        if _signature(os.fstat(f.fileno())) != sig:
            raise OSError(f"{path} changed while it was being read")
    value = h.hexdigest()
    if started - max(sig[3], sig[4]) > _RACY_NS:
        _cache[real] = (sig, value)
    else:
        _cache.pop(real, None)
    return value


def write_json(path, data):
    """Write JSON so that readers see either the old or the complete new file, also after a power loss."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    try:
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(data, f, indent=2, default=str)
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)
    return path


def write_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    try:
        tmp.write_text(text, encoding="utf-8")
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)
    return path


def _plain(value):
    """The value as it looks after a round trip through JSON, so recorded and current requests compare equal."""
    return json.loads(json.dumps(value, sort_keys=True, default=str))


def differences(old, new, prefix=""):
    """Names of the entries that differ between two requests."""
    if isinstance(old, dict) and isinstance(new, dict):
        out = []
        for k in sorted(set(old) | set(new)):
            if old.get(k) != new.get(k):
                out += differences(old.get(k), new.get(k), f"{prefix}{k}.") if (
                    isinstance(old.get(k), dict) and isinstance(new.get(k), dict)) else [f"{prefix}{k}"]
        return out
    return [prefix.rstrip(".")] if old != new else []


class SampleEvidence:
    def __init__(self, project, stage):
        self.project = project
        self.dir = project.path("checkpoints", "samples", stage)

    def file(self, sid):
        return self.dir / f"{sid}.json"

    def read(self, sid):
        try:
            data = json.loads(self.file(sid).read_text(encoding="utf-8"))
            return data if isinstance(data, dict) and data.get("schema") == SCHEMA else None
        except (OSError, ValueError):
            return None

    def record(self, sid, request, outputs, extra=None):
        write_json(self.file(sid), {
            "schema": SCHEMA, "sample": sid, "request": _plain(request), "extra": extra,
            "outputs": [{"path": self.project.rel(o), "sha256": digest(o)} for o in outputs]})

    def forget(self, sid=None):
        """Withdraw the evidence (before outputs are overwritten, or for a forced re-run). Outputs are not touched."""
        for f in ([self.file(sid)] if sid else sorted(self.dir.glob("*.json"))):
            f.unlink(missing_ok=True)

    def why_not(self, sid, request, outputs):
        """None if the outputs may be reused for this request, else the reason in plain language."""
        rec = self.read(sid)
        if rec is None:
            return "no record of how the existing files were made"
        changed = differences(rec["request"], _plain(request))
        if changed:
            return "changed since the last run: " + ", ".join(changed[:4])
        recorded = {o["path"]: o["sha256"] for o in rec["outputs"]}
        if set(recorded) != {self.project.rel(o) for o in outputs}:
            return "the set of output files differs"
        for path, sha in recorded.items():
            f = self.project.abs(path)
            if not f.is_file():
                return f"missing output: {path}"
            if digest(f) != sha:
                return f"content changed: {path}"
        return None
