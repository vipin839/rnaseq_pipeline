"""Stage checkpoints.

A checkpoint records, for a completed stage: every output with its full SHA-256, the parameters and tool versions
used, and the fingerprints of the upstream checkpoints it depended on. A checkpoint is trusted only if:

  1. every recorded output still exists with the recorded content,
  2. every upstream checkpoint is still valid and unchanged, and
  3. the stage's own re-validation function (e.g. BAM quickcheck) passes.

`verify_files(deep=False)` is a quick, PROVISIONAL check for status displays: a file whose size, modification time
and change time are as recorded is not read again. Before results are reused, `deep=True` compares full contents.
"""
import hashlib
import json
import os
import uuid
from datetime import datetime
from pathlib import Path

from . import __version__
from .evidence import digest, write_json

SCHEMA = 2                    # 2: full SHA-256 of every output, tool versions
LEGACY = "recorded by an older version without a full checksum"
sha256 = digest


def now():
    return datetime.now().isoformat(timespec="seconds")


def fingerprint(path):
    """Identity of a file for the manifest."""
    p = Path(path)
    return {"size": p.stat().st_size, "sha256": digest(p)}


def describe_file(project, path):
    p = Path(path)
    sha = digest(p)
    st = p.stat()
    return {"path": project.rel(p), "size": st.st_size, "mtime_ns": st.st_mtime_ns, "ctime_ns": st.st_ctime_ns,
            "sha256": sha}


class Checkpoints:
    def __init__(self, project):
        self.project = project
        self.dir = project.path("checkpoints")

    def file(self, stage):
        return self.dir / f"{stage}.json"

    def fingerprint(self, stage):
        """Content fingerprint: output contents + params, never timestamps, so re-running a stage that reproduces
        identical outputs does not invalidate downstream stages."""
        data = self.read(stage)
        if data is None:
            return None
        if data.get("schema", 1) >= 2:
            # files outside the project (shared reference store) count by name and content: relinking them after a
            # verified move must not change what the results were made from
            outs = [(Path(o["path"]).name if os.path.isabs(o["path"]) else o["path"], o["sha256"])
                    for o in data["outputs"]]
        else:
            outs = [(o["path"], o["size"], o.get("sha256") or o["mtime_ns"]) for o in data["outputs"]]
        blob = json.dumps({"outputs": outs, "params": data.get("params")}, sort_keys=True, default=str)
        return hashlib.sha256(blob.encode()).hexdigest()

    def write(self, stage, outputs, params=None, depends_on=(), summary=None, tools=None):
        outs = []
        for o in outputs:
            o = Path(o)
            if o.is_dir():
                for sub in sorted(o.rglob("*")):
                    if sub.is_file():
                        outs.append(describe_file(self.project, sub))
            elif o.exists():
                outs.append(describe_file(self.project, o))
            else:
                raise FileNotFoundError(f"checkpoint output missing: {o}")
        data = {
            "schema": SCHEMA, "stage": stage, "completed_at": now(), "pipeline_version": __version__,
            "outputs": outs, "params": params or {}, "summary": summary or {}, "tools": tools or {},
            "depends_on": {d: self.fingerprint(d) for d in depends_on},
        }
        write_json(self.file(stage), data)
        return data

    def read(self, stage):
        try:
            with open(self.file(stage), encoding="utf-8") as fh:
                data = json.load(fh)
        except (OSError, ValueError):
            return None
        return data if isinstance(data, dict) and isinstance(data.get("outputs"), list) else None

    def exists(self, stage):
        return self.file(stage).exists()

    def verify_files(self, stage, deep=False):
        """Check recorded outputs. Returns list of problems."""
        data = self.read(stage)
        if data is None:
            return ["checkpoint missing or unreadable"]
        problems = []
        for o in data["outputs"]:
            p = self.project.abs(o["path"])
            if not p.exists():
                problems.append(f"missing output: {o['path']}")
                continue
            st = p.stat()
            if st.st_size != o["size"]:
                problems.append(f"size changed: {o['path']}")
            elif "sha256" not in o:
                if deep:
                    problems.append(f"{LEGACY}: {o['path']}")
                elif st.st_mtime_ns != o["mtime_ns"]:
                    problems.append(f"modified since checkpoint: {o['path']}")
            elif deep or st.st_mtime_ns != o["mtime_ns"] or st.st_ctime_ns != o.get("ctime_ns", st.st_ctime_ns):
                try:
                    same = digest(p) == o["sha256"]
                except OSError as e:
                    problems.append(f"unreadable output: {o['path']} ({e.strerror or e})")
                    continue
                if not same:
                    problems.append(f"content changed: {o['path']}")
        for dep, fp in data.get("depends_on", {}).items():
            if self.fingerprint(dep) != fp:
                problems.append(f"upstream stage '{dep}' changed or was re-run")
        return problems

    def invalidate(self, stage, reason):
        """Move a checkpoint aside (never deletes outputs)."""
        f = self.file(stage)
        if f.exists():
            dest = f.with_suffix(f".invalid.{now().replace(':', '')}.{uuid.uuid4().hex[:8]}.json")
            os.replace(f, dest)
            self.project.log_event(f"checkpoint {stage} invalidated: {reason}")
