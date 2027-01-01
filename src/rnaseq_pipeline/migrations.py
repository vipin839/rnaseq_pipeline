"""Brings the project file of an older version up to date.

Each step only adds information, so a version 1.1.2 program can still open the project afterwards
(it repeats steps that 1.2.0 has recorded, because it does not know the stricter checkpoints). The previous file
is kept, and `rollback` puts it back. Nothing is changed when a project is only looked at or validated.
"""
import copy
import json
import os
import shutil
from datetime import datetime
from pathlib import Path

from . import PipelineError

CURRENT = 2


def version(state):
    return int(state.get("schema") or 1)


def _to_2(state):
    """Labels as the data source gave them, and which layout of the project folder is in use."""
    done = []
    for sid, rec in (state.get("samples") or {}).items():
        if not rec.get("original_label"):
            orig = (rec.get("original") or {}).get("r1")
            rec["original_label"] = (rec.get("metadata") or {}).get("sample_title") or \
                (Path(orig).name if orig else rec.get("accession") or sid)
            done.append(sid)
    if not state.get("display_name"):
        state["display_name"] = state.get("name")
    return [f"original label recorded for {len(done)} sample(s)", "display name recorded"]


STEPS = {2: _to_2}


def pending(state):
    """(new state, [what changes]) without changing anything."""
    new, notes = copy.deepcopy(state), []
    if version(state) > CURRENT:
        raise PipelineError("this project was made by a newer version of the program",
                            remedy="update the program (pip install -U bulk-rnaseq-pipeline) and open it again")
    for v in range(version(state) + 1, CURRENT + 1):
        notes += [f"project file {v - 1} -> {v}: {x}" for x in STEPS[v](new)]
        new["schema"] = v
    return new, notes


def apply(project):
    """Update a locked project; returns the notes ([] if it is up to date)."""
    new, notes = pending(project.state)
    if not notes:
        return []
    backup = project.path("superseded", f"project-file-{version(project.state)}-{datetime.now():%Y%m%dT%H%M%S}.json")
    backup.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(project.state_file, backup)
    project.state = new
    project.log_event(f"project file updated to {CURRENT}; the previous one is {project.rel(backup)}")
    return notes


def rollback(project):
    """Put the project file from before the last update back (locked project)."""
    found = sorted(project.path("superseded").glob("project-file-*.json"))
    if not found:
        raise PipelineError("no earlier project file is kept in this project")
    json.loads(found[-1].read_text(encoding="utf-8"))
    keep = project.path("superseded", f"rolled-back-{datetime.now():%Y%m%dT%H%M%S}.json")
    shutil.copy2(project.state_file, keep)
    os.replace(found[-1], project.state_file)
    project.reload()
    return keep
