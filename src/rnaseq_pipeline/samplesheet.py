"""Sample sheet: a table (TSV or CSV) that names local FASTQ files, one line per sequencing run.

Every problem of the sheet is reported with its line, so that it can be corrected in one go. Groups are only taken
from columns the user filled in; they are never derived from names, and the design still has to be confirmed."""
import csv
import io
import re
from pathlib import Path

from . import PipelineError
from . import validators as V

COLUMNS = ("sample", "r1", "r2", "biological_sample")
TEMPLATE = """\
# One line per sequencing run. Lines that begin with # are ignored.
# sample: a short unique name (letters, digits, _ and -)
# r1, r2: the read files; leave r2 empty for single-end data. Paths may be relative to this sheet.
# biological_sample: give runs of the same biological sample the same name here; their reads are added together.
#   Different animals, plants or cultures are different biological samples. Empty: the run is its own sample.
# You can add columns such as condition or batch. They are shown to you again before anything is compared.
sample\tr1\tr2\tbiological_sample
#control_1\treads/control_1_R1.fastq.gz\treads/control_1_R2.fastq.gz\t
"""


def write_template(path):
    path = Path(path).expanduser()
    if path.is_dir():
        path = path / "samples.tsv"
    try:
        with open(path, "x", encoding="utf-8", newline="\n") as f:
            f.write(TEMPLATE)
    except FileExistsError:
        raise PipelineError(f"the file exists already: {path}", remedy="choose another name") from None
    except OSError as e:
        raise PipelineError(f"the template cannot be written: {path}", cause=str(e),
                            remedy="choose a folder you can write to") from e
    return path


def write(path, samples):
    """The current sample list as a sheet that can be edited and read again."""
    path = write_template(path)
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows([s["id"], s["r1"], s["r2"] or "", s["bio_unit"]] for s in samples)
    return path


def read(path):
    """-> (samples as from data_manager.pair_files, {biological sample: {column: value}}). Raises with all problems."""
    path = Path(path).expanduser()
    try:
        text = path.read_text(encoding="utf-8-sig")
    except UnicodeDecodeError:
        raise PipelineError(f"the sample sheet is not a text file: {path}",
                            remedy="in the spreadsheet program, save it as 'Text (tab delimited)' or 'CSV UTF-8'") from None
    except OSError as e:
        raise PipelineError(f"the sample sheet cannot be read: {path}", cause=str(e), remedy="check the path") from e
    lines = [(n, x) for n, x in enumerate(text.splitlines(), 1) if x.strip() and not x.lstrip('"').startswith("#")]
    if not lines:
        raise PipelineError("the sample sheet has no lines", remedy="add a header line and one line per run")
    first = lines[0][1]
    sep = max("\t;,", key=first.count)
    rows = [(n, [c.strip() for c in next(csv.reader(io.StringIO(x), delimiter=sep), [])]) for n, x in lines]
    head = [re.sub(r"[ -]+", "_", c.lower()) for c in rows[0][1]]
    while head and not head[-1]:
        head.pop()
    bad = [f"line {rows[0][0]}: the column '{c}' is missing" for c in ("sample", "r1") if c not in head]
    bad += [f"line {rows[0][0]}: the column '{c}' is there twice" for c in sorted(set(head)) if head.count(c) > 1]
    extra = [c for c in head if c not in COLUMNS]
    for c in extra:
        try:
            V.column_name(c)
        except ValueError as e:
            bad.append(f"line {rows[0][0]}: column '{c}': {e}")
    if bad:
        raise _problems(path, bad)
    samples, groups, names, files = [], {}, {}, {}
    for n, cells in rows[1:]:
        if len(cells) > len(head) and any(cells[len(head):]):
            bad.append(f"line {n}: more cells than columns")
            continue
        rec = dict(zip(head, cells + [""] * len(head)))
        sid, unit = rec["sample"], rec.get("biological_sample") or rec["sample"]
        for what, v in {"sample": sid, "biological_sample": unit}.items():
            try:
                V.sample_name(v)
            except ValueError as e:
                bad.append(f"line {n}: {what} '{v}': {e}")
        if sid.casefold() in names:
            bad.append(f"line {n}: the sample name '{sid}' is used already in line {names[sid.casefold()]}"
                       " (capital and small letters count as the same)")
        names.setdefault(sid.casefold(), n)
        mates = []
        for col in ("r1", "r2"):
            v = rec.get(col) or ""
            if not v:
                if col == "r1":
                    bad.append(f"line {n}: r1 is empty")
                mates.append(None)
                continue
            f = Path(v).expanduser()
            f = f if f.is_absolute() else path.resolve().parent / f
            mates.append(f)
            if not re.search(r"\.(fastq|fq)(\.gz)?$", f.name, re.I):
                bad.append(f"line {n}: {col}: not a FASTQ file name (.fastq, .fq, also with .gz): {v}")
            elif not f.is_file():
                bad.append(f"line {n}: {col}: file not found: {f}")
            elif f.resolve() in files:
                bad.append(f"line {n}: {col}: this file is used already in line {files[f.resolve()]}: {v}")
            else:
                files[f.resolve()] = n
        values = {}
        for c in extra:
            try:
                values[c] = V.factor_level(rec[c]) if rec[c] else ""
            except ValueError as e:
                bad.append(f"line {n}: {c} '{rec[c]}': {e}")
        if unit in groups and groups[unit][1] != values:
            bad.append(f"line {n}: '{unit}' has other values in {', '.join(extra)} than in line {groups[unit][0]}, but it "
                       "is the same biological sample")
        groups.setdefault(unit, (n, values))
        samples.append({"id": sid, "raw_name": sid, "r1": mates[0], "r2": mates[1], "bio_unit": unit, "line": n})
    if not samples and not bad:
        bad.append("there is a header but no sample")
    layouts = {s["r2"] is not None: s["line"] for s in reversed(samples)}
    if len(layouts) > 1:
        bad.append(f"paired-end (line {layouts[True]}) and single-end (line {layouts[False]}) runs cannot be in one project")
    if bad:
        raise _problems(path, bad)
    return samples, {u: v for u, (_, v) in groups.items()} if extra else {}


def _problems(path, bad):
    shown = "\n".join(f"  {x}" for x in bad[:25]) + (f"\n  ... and {len(bad) - 25} more" if len(bad) > 25 else "")
    e = PipelineError(f"{len(bad)} problem(s) in the sample sheet {path.name}:\n{shown}",
                      remedy="correct these lines in the sheet, save it and choose it again")
    e.problems = bad
    return e
