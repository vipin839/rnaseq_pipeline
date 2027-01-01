"""Project directory layout and persistent project state (project.json)."""
import errno
import fcntl
import json
import os
import uuid
from datetime import datetime
from pathlib import Path

from . import PipelineError, __version__
from . import config as C
from . import migrations
from . import validators as V
from .evidence import write_json
from .secrets import strip_user_settings

# Overridden by config key `projects_dir` or --projects-dir; never inside the (possibly read-only) package.
DEFAULT_PROJECTS_DIR = Path.home() / "rnaseq_projects"

LAYOUT = [
    "config",
    "data/raw", "data/fastq", "data/trimmed", "data/metadata",
    "reference/genome", "reference/annotation", "reference/transcriptome", "reference/index",
    "reference/checksums", "reference/logs",
    "qc/fastqc_raw", "qc/multiqc_raw", "qc/fastqc_trimmed", "qc/multiqc_trimmed", "qc/assessment",
    "alignment/sam", "alignment/bam", "alignment/index", "alignment/reports", "alignment/logs",
    "stringtie/abundance", "stringtie/merged",
    "featurecounts/logs",
    "counts",
    "results/deseq2", "results/upregulated", "results/downregulated", "results/plots", "results/tables",
    "logs", "reports", "checkpoints", "temp", "pipeline_manifest",
]


def now():
    return datetime.now().isoformat(timespec="seconds")


class Project:
    def __init__(self, root):
        self.root = Path(root).resolve()
        self.state_file = self.root / "project.json"
        self.state = {}
        self._lock_fh = None

    # ---------- creation / loading ----------
    @classmethod
    def create(cls, name, parent=None, base_config=None):
        name = V.project_name(name)
        parent = Path(parent or DEFAULT_PROJECTS_DIR).expanduser().resolve()
        root = parent / f"RNAseq_{name}" if not name.startswith("RNAseq_") else parent / name
        if root.exists() and any(root.iterdir()):
            raise PipelineError(f"project directory already exists and is not empty: {root}",
                                remedy="choose another name or use 2 (Resume a project)")
        p = cls(root)
        for d in LAYOUT:
            (root / d).mkdir(parents=True, exist_ok=True)
        p.state = {
            "schema": migrations.CURRENT, "project_id": str(uuid.uuid4()), "name": name, "display_name": name,
            "created": now(),
            "pipeline_version": __version__, "data_source": None, "accessions": [],
            "samples": {}, "read_type": None, "reference": None, "strandedness": None,
            "qc_decision": None, "design": None, "selected_samples": None, "history": [],
        }
        C.save_yaml(strip_user_settings(base_config or C.load_yaml(C.DEFAULT_CONFIG)),
                    root / "config" / "project_config.yaml")
        p.save()
        return p

    @classmethod
    def open(cls, root):
        """Load a project. Never writes: a project can be inspected on read-only storage or as an archive.
        Work on a project starts with lock(), which also calls prepare()."""
        p = cls(root)
        if not p.state_file.exists():
            raise PipelineError(f"not a pipeline project (no project.json): {p.root}")
        p.reload()
        return p

    def reload(self):
        try:
            state = json.loads(self.state_file.read_text(encoding="utf-8"))
        except ValueError as e:
            raise PipelineError(f"the project file is damaged: {self.state_file}", cause=str(e),
                                remedy="restore project.json from a backup; the results themselves are not affected"
                                ) from e
        if not isinstance(state, dict) or not isinstance(state.get("samples"), dict) or not state.get("name"):
            raise PipelineError(f"not a pipeline project file: {self.state_file}")
        self.state = state

    def prepare(self):
        """Recreate missing folders and drop credentials an older version stored (needs the project lock)."""
        for d in LAYOUT:
            (self.root / d).mkdir(parents=True, exist_ok=True)
        self._remove_stored_credentials()
        migrations.apply(self)

    def _remove_stored_credentials(self):
        """Older versions copied the NCBI API key/email into the project config; remove them."""
        if not self.config_path.exists():
            return False
        raw = C.load_yaml(self.config_path)
        clean = strip_user_settings(raw)
        if clean != raw:
            C.save_yaml(clean, self.config_path)
            return True
        return False

    @staticmethod
    def list_projects(parent=None):
        parent = Path(parent or DEFAULT_PROJECTS_DIR).expanduser()
        if not parent.is_dir():
            return []
        return sorted(d for d in parent.iterdir() if (d / "project.json").exists())

    def save(self):
        write_json(self.state_file, self.state)

    # ---------- locking (one pipeline process per project) ----------
    def lock(self, prepare=True):
        if self._lock_fh:
            return
        lock_file = self.root / ".lock"
        try:
            # never truncated before the lock is held: the file names the process that owns the project
            fh = open(lock_file, "a+", encoding="utf-8")
        except OSError as e:
            if e.errno not in (errno.EACCES, errno.EPERM, errno.EROFS):
                raise
            raise PipelineError(f"the project folder is read-only for your user: {self.root}",
                                cause="work on a project writes results, logs and checkpoints into its folder",
                                remedy=f"check it without changes: rnaseq-pipeline --validate-project '{self.root}'; "
                                       f"to continue it, make it writable (chmod -R u+w '{self.root}') or copy it "
                                       "to a writable location") from e
        try:
            fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            fh.seek(0)
            owner = fh.read(20).strip()
            fh.close()
            raise PipelineError("this project is already open in another pipeline process"
                                + (f" (process {owner})" if owner.isdigit() else ""),
                                remedy="close the other session first") from None
        self._lock_fh = fh
        fh.truncate(0)
        fh.write(str(os.getpid()))
        fh.flush()
        if self.state_file.exists():
            self.reload()       # another process may have changed the project between open() and lock()
            if prepare:
                self.prepare()

    def unlock(self):
        if self._lock_fh:
            fcntl.flock(self._lock_fh, fcntl.LOCK_UN)
            self._lock_fh.close()
            self._lock_fh = None

    # ---------- paths ----------
    def path(self, *parts):
        return self.root.joinpath(*parts)

    @property
    def name(self):
        return self.state["name"]

    @property
    def config_path(self):
        return self.path("config", "project_config.yaml")

    def config(self):
        return C.load(self.config_path)

    def save_config(self, cfg):
        C.save_yaml(strip_user_settings(cfg), self.config_path)

    def rel(self, p):
        """Path as recorded in the project: relative when the file is reached inside the project, also if it is a
        link to a file elsewhere (the content is recorded separately), so records stay valid when the project moves."""
        p = Path(os.path.abspath(self.root / p))
        for candidate in (p, p.parent.resolve() / p.name):   # the project itself may be reached through a link
            if candidate.is_relative_to(self.root):
                return str(candidate.relative_to(self.root))
        return str(p)

    def abs(self, p):
        p = Path(p)
        return p if p.is_absolute() else self.root / p

    # ---------- samples ----------
    @property
    def samples(self):
        return self.state["samples"]

    def add_sample(self, sid, **fields):
        sid = V.sample_name(sid)
        if sid in self.samples:
            raise PipelineError(f"duplicate sample name: {sid}")
        alike = [s for s in self.samples if s.casefold() == sid.casefold()]
        if alike:       # the files of both would be one and the same on a Windows or macOS disk, and people mix them up
            raise PipelineError(f"sample names differ only in upper and lower case: {alike[0]} and {sid}",
                                remedy="give one of them a clearly different name")
        rec = {"id": sid, "status": "OK", "fail_reason": None, "metadata": {}}
        rec.update(fields)
        self.samples[sid] = rec
        return rec

    def active_samples(self):
        """Samples that are selected for processing and not FAILED/EXCLUDED, in stable order."""
        sel = self.state.get("selected_samples")
        out = []
        for sid, rec in self.samples.items():
            if sel is not None and sid not in sel:
                continue
            if rec.get("status") in ("FAILED", "EXCLUDED"):
                continue
            out.append(sid)
        return out

    def mark_failed(self, sid, reason, stage):
        rec = self.samples[sid]
        rec["status"] = "FAILED"
        rec["fail_reason"] = reason
        rec["failed_stage"] = stage
        self.save()

    def fastqs(self, sid, trimmed=None):
        """Return (r1, r2|None) to use for sample. trimmed=None -> use trimmed if trimming completed."""
        rec = self.samples[sid]
        use_trim = rec.get("trimmed") and (trimmed is None or trimmed)
        if trimmed is False:
            use_trim = False
        src = rec["trimmed"] if use_trim else rec
        r1 = self.abs(src["r1"])
        r2 = self.abs(src["r2"]) if src.get("r2") else None
        return r1, r2

    def is_paired(self):
        return self.state.get("read_type") == "paired"

    def log_event(self, event):
        self.state.setdefault("history", []).append({"time": now(), "event": event})
        self.save()
