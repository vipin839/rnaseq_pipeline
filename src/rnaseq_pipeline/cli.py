"""Interactive terminal application: main menu, project wizard, resume/validate, dependencies, references."""
import argparse
import contextlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

from . import dashboard, doctor, export, headless, migrations, project_health, relocate, samplesheet
from . import (PipelineError, Terminated, USER_STATE_DIR, install_signal_handlers, UserAbort, __version__, alignment, data_manager, dependency_manager, entrez, environment_manager, logger, reference_manager, runner, storage, system_check, ui, workflow)
from . import config as C
from . import validators as V
from .project import DEFAULT_PROJECTS_DIR, Project

MAIN_MENU = ["New project", "Resume a project", "Validate a project (reads everything, changes nothing)",
             "Setup and repair (programs)", "References (genomes)", "Results (reports)", "Settings", "Exit"]
# setting: what it does; everything else is reached by its name
COMMON_SETTINGS = {
    "threads": "processor cores to use ('auto' or a number)",
    "max_memory_gb": "memory limit in GB ('auto' or a number)",
    "alpha": "limit for the adjusted p-value",
    "log2fc_threshold": "smallest change, as log2 (1 means twofold)",
    "trim_adapters": "trimming: ask, always or never",
}


PROJECT_MENU = [
    "Continue (run the remaining steps)", "Run one step again", "Select samples (all or some)",
    "Samples: state, leave out, take back", "Choose or replace the reads", "Change the reference",
    "Groups and comparisons (edit and confirm)", "Clean up intermediate files", "Dry run (show what would run)",
    "Return to main menu", "All steps in detail", "Report", "Compare two runs",
    "Write a bundle (share or archive)", "Check everything (reads all files, changes nothing)",
    "Does a result depend on one sample? (optional; repeats the test without each sample)"]


def file_problem(e):
    return PipelineError("a file or folder could not be used", cause=str(e),
                         remedy="check that it exists, that you may write to it and that the disk is not full")


class App:
    def __init__(self, args):
        self.args = args
        self.failed = False              # the last action in a project menu ended with an error
        self.cfg = C.load()
        self.config_sources = [str(C.DEFAULT_CONFIG)]
        overrides = []
        if C.USER_CONFIG.is_file():
            overrides.append(("user config", C.USER_CONFIG))
        if args.config:
            try:
                overrides.append(("--config", V.existing_file(args.config)))
            except ValueError as e:
                raise PipelineError(f"--config: {e}", remedy="check the path of your personal config file, "
                                    "e.g. ~/my_rnaseq.yaml") from e
        for label, path in overrides:
            try:
                extra = C.load_yaml(path)
            except yaml.YAMLError as e:
                raise PipelineError(f"{label}: {path} is not valid YAML", cause=str(e)[:300],
                                    remedy="fix the file (indentation, quotes) and start again") from e
            if not isinstance(extra, dict):
                raise PipelineError(f"{label}: {path} must contain settings like 'ncbi:' / 'threads:'")
            self.cfg = C.deep_merge(self.cfg, extra)
            self.config_sources.append(str(path))
        C.require_valid(self.cfg, os.cpu_count())
        entrez.configure(self.cfg)
        self.envs = environment_manager.Environments(self.cfg)
        self.envs.activate()
        self.projects_dir = Path(os.path.expanduser(args.projects_dir or self.cfg.get("projects_dir")
                                                    or str(DEFAULT_PROJECTS_DIR)))

    # ------------------------------------------------------------------ helpers
    def sysinfo(self, path=None):
        return system_check.collect(path or self.projects_dir, r_bin=self.envs.rscript(),
                                    conda_bin=self.envs.conda_bin())

    def context(self, project):
        cfg = project.config()
        C.require_valid(cfg, os.cpu_count())
        envs = environment_manager.Environments(cfg)
        envs.activate()
        info = self.sysinfo(project.root)
        ctx = workflow.Context(project, cfg, envs, info, dry_run=self.args.dry_run, auto=self.args.auto)
        return ctx

    def headless_run(self, root, decisions=None, events=None):
        """Run the remaining steps without prompts (see headless.py / docs/HEADLESS_CONTRACT.md)."""
        p = Project.open(root)
        p.lock()                        # before anything is written: another run may own the project
        try:
            session = headless.Session(p.root, decisions, events)   # ContractError for a bad decisions file
        except BaseException:
            p.unlock()
            raise
        logger.attach_project(p.path("logs"))
        ui.HEADLESS = session
        session.capture_output()
        session.emit("run_started", pipeline_version=__version__, pid=os.getpid())
        try:
            missing = ([] if p.active_samples() else ["no usable samples"]) + \
                      ([] if p.state.get("reference") else ["no reference selected"])
            if missing:
                return session.finish("failed", headless.EXIT_FAILED,
                                      error={"problem": "; ".join(missing), "stage": None,
                                             "remedy": "create the project with samples and a reference"})
            if workflow.run_pipeline(self.context(p)):
                return session.finish("completed", headless.EXIT_OK, warnings=session.warnings)
            if session.last_error:
                return session.finish("failed", headless.EXIT_FAILED, error=session.last_error)
            return session.finish("stopped", headless.EXIT_STOPPED, reason=session.stop_reason)
        except headless.DecisionRequired:
            return session.finish("awaiting_decision", headless.EXIT_DECISION)
        except headless.ContractError as e:
            return session.finish("failed", headless.EXIT_FAILED,
                                  error={"problem": str(e), "stage": session.stage,
                                         "cause": "headless contract violation"})
        except Terminated as e:
            session.finish("terminated", headless.EXIT_TERMINATED, reason=e.signame)
            return headless.EXIT_TERMINATED
        except PipelineError as e:
            ui.explain_failure(e)
            return session.finish("failed", headless.EXIT_FAILED, error=session.last_error)
        finally:
            ui.HEADLESS = None
            session.close()
            p.unlock()

    def open_project(self, root):
        p = Project.open(root)
        if not self.args.dry_run:
            p.lock()
        logger.attach_project(p.path("logs"))
        ui.info(f"opened project {p.name} ({p.root})")
        return p

    # ------------------------------------------------------------------ main menu
    def main_menu(self):
        first = True
        while True:
            c = None
            try:
                ui.header("BULK RNA-seq ANALYSIS PIPELINE")
                gone = dashboard.home(self)
                if first and gone and sys.stdin.isatty() and sys.stdout.isatty():
                    first = False
                    self.offer_setup()
                    continue
                first = False
                c = ui.choose("MAIN MENU", MAIN_MENU)
                if c == 7:
                    print("Goodbye.")
                    return 0
                [self.new_project, self.resume_project, self.validate_project, self.manage_dependencies,
                 self.manage_references, self.view_reports, self.configuration][c]()
            except UserAbort as e:
                ui.info(f"returned to main menu ({e})")
                if str(e) == "input closed":
                    return 0
            except PipelineError as e:
                ui.explain_failure(e)
            except OSError as e:
                ui.explain_failure(file_problem(e))
            except Terminated:
                raise
            except KeyboardInterrupt:
                if c is None:                    # at the menu itself: leave the program
                    raise
                print()
                ui.info("interrupted: nothing was accepted; you are back at the main menu")
            finally:
                logger.detach_project()

    def offer_setup(self):
        """First start without the scientific programs: show what an installation would do and ask."""
        from . import setup_runtime
        print()
        print(ui.fill("The scientific programs are not on this computer yet. They can be installed now, only for your "
                      "user and without administrator rights. You see the size and the place before you agree."))
        if ui.ask_yes_no("Show the installation?", True):
            setup_runtime.run(app=self)
            self.envs = environment_manager.Environments(self.cfg)
            self.envs.activate()

    # ------------------------------------------------------------------ 1. new project
    def new_project(self):
        ui.header("NEW RNA-seq PROJECT")
        info = self.sysinfo()
        system_check.display(info)
        crit, warns = system_check.assess(info, cfg=self.cfg)
        for w in warns:
            ui.warn(w)
        if crit:
            for c in crit:
                ui.error(c)
            raise PipelineError("critical infrastructure problem — cannot create a project here",
                                remedy="fix the problems above (or choose another location) and retry")
        if not self.check_dependencies(quiet=True):
            if not ui.ask_yes_no("Some required software is missing. Continue creating the project anyway? "
                                 "(they can be installed later: main menu 4)", default=True):
                return
        name = ui.ask("Project name", validator=V.project_name)
        loc = ui.ask("Parent directory for the project", default=str(self.projects_dir),
                     validator=lambda v: str(Path(os.path.expanduser(v)).resolve()))
        linfo = self.sysinfo(loc)
        crit, warns = system_check.assess(linfo, cfg=self.cfg)
        for w in warns:
            ui.warn(w)
        if crit:
            for c in crit:
                ui.error(c)
            raise PipelineError(f"location {loc} is not suitable", remedy="choose a directory on an ext4/xfs disk")
        p = Project.create(name, loc, base_config=self.cfg)
        p.lock()
        try:
            self._set_up_project(p, name, linfo)
        finally:
            p.unlock()

    def _set_up_project(self, p, name, linfo):
        logger.attach_project(p.path("logs"))
        created_on = p.path("pipeline_manifest", "system_at_creation.txt")   # the report writes its own record later
        created_on.write_text("\n".join(f"{k}: {v}" for k, v in linfo.items()) + "\n")
        ctx = self.context(p)
        ctx.cp.write("project_initialized", [created_on],
                     params={"name": name})
        ui.ok(f"project created: {p.root}")
        try:
            self.choose_data(p)
            self.select_reference(p)
        except (UserAbort, KeyboardInterrupt):
            ui.info(f"project '{p.name}' was saved without complete inputs. Open it again with 2 (Resume a project) "
                    "and you will be asked for what is missing.")
            raise
        self.optional_databases(p)
        self.select_samples(p)
        self.preview_work(p)
        if ui.ask_yes_no("Start the pipeline now?", default=True):
            workflow.run_pipeline(self.context(p))

    def preview_work(self, p):
        """What a new project will do and need, before the first large download or calculation."""
        ctx = self.context(p)
        rows, need = [], 0.0
        for i, st in enumerate(workflow.STAGES, 1):
            try:
                gb = st.estimate_gb(ctx)
            except (OSError, KeyError, ValueError, TypeError, PipelineError):
                gb = None                        # depends on files that do not exist yet
            need += gb or 0
            rows.append((i, st.title, "yes" if st.key in dashboard.DECISIONS else "",
                         "later" if gb is None else f"{gb:.1f} GB" if gb >= 0.05 else ""))
        ui.section("WHAT WILL RUN")
        ui.table(rows, ["#", "Step", "Asks you", "Disk space"], max_col=60)
        units = {p.samples[s].get("bio_unit") or s for s in ctx.samples}
        ui.kv([("Samples", f"{len(units)} biological samples from {len(ctx.samples)} sequencing runs"),
               ("Reads", f"{p.state.get('read_type') or 'type not known yet'}"),
               ("Disk space", f"at least {need:.1f} GB as far as known now; {ctx.sysinfo['disk_free_gb']:.0f} GB are free"),
               ("Computer", f"{ctx.threads} of {ctx.sysinfo['cpu_cores']} cores, "
                            f"{ctx.sysinfo['ram_total_gb']:.0f} GB memory")])
        print(ui.fill("Each large step is shown before it starts. You can stop at any time and continue later."))

    # ------------------------------------------------------------------ data input
    def choose_data(self, p):
        while True:
            c = ui.choose("DATA INPUT", ["Search NCBI for a dataset (keywords / fields, no accession needed)",
                                         "NCBI SRA accession(s)", "NCBI GEO accession", "ENA accession(s)",
                                         "Local FASTQ files", "Existing project data",
                                         "Local FASTQ files listed in a sample sheet (TSV or CSV)",
                                         "Write an empty sample sheet to fill in"])
            try:
                if c == 0:
                    self._entrez_search(p)
                elif c in (1, 2, 3):
                    self._public(p, {1: "sra", 2: "geo", 3: "ena"}[c])
                elif c == 4:
                    self._local(p)
                elif c == 6:
                    self._sheet(p)
                elif c == 7:
                    target = ui.ask("Name of the new sheet", default=str(Path.cwd() / "samples.tsv"))
                    ui.ok(f"written: {samplesheet.write_template(target)}")
                    print(ui.fill("Fill it in with a spreadsheet program or an editor, save it as text (TSV or CSV), "
                                  "then choose 7."))
                    continue
                else:
                    samples = data_manager.existing_project_fastqs(p)
                    self._confirm_local(p, samples, mode="symlink", source="existing")
                return
            except (PipelineError, ValueError) as e:
                ui.error(str(e))
                if not ui.ask_yes_no("Try again?", default=True):
                    raise UserAbort("data input cancelled") from e

    def _entrez_search(self, p):
        """Interactive NCBI discovery: GEO series or SRA runs, with einfo-driven field menus."""
        while True:
            db = ui.choose("SEARCH NCBI", ["GEO datasets (series) — recommended: gives sample descriptions",
                                           "SRA runs (sequencing runs directly)",
                                           "Show searchable fields (indexes) of a database",
                                           "Back to data input"])
            if db == 3:
                return
            if db == 2:
                self._show_indexes()
                continue
            term = self._build_query("gds" if db == 0 else "sra")
            if not term:
                continue
            if db == 0:
                if self._geo_results(p, term):
                    return
            elif self._sra_results(p, term):
                return

    def _show_indexes(self):
        dbs = ["gds", "sra", "bioproject", "biosample", "assembly", "taxonomy"]
        i = ui.choose("Database", dbs)
        flds, total = entrez.fields(dbs[i])
        ui.section(f"SEARCHABLE FIELDS of '{dbs[i]}' ({total:,} records)")
        ui.table([(f["name"], f["fullname"], f["description"]) for f in flds],
                 ["Index", "Name", "Description"], max_col=58)
        print("\n  Use them as  value[Index]  — e.g.  \"Homo sapiens\"[Organism] AND rna seq[Strategy]")
        ui.pause()

    def _build_query(self, db):
        """Free-text plus optional field terms taken from the database's own index list."""
        parts = []
        free = ui.ask("Keywords (free text, e.g. biofilm dexamethasone; blank to use only fields)",
                      allow_empty=True, default="")
        if free:
            parts.append((free, None))
        if ui.ask_yes_no("Add field restrictions (organism, strategy, date, ...)?", default=True):
            common = {"gds": [("Organism", "Organism"), ("DataSet Type", "DataSet Type"),
                              ("Entry Type", "Entry Type"), ("Title", "Title"),
                              ("Publication Date", "Publication Date")],
                      "sra": [("Organism", "Organism"), ("Strategy", "Strategy"), ("Platform", "Platform"),
                              ("Layout", "Layout"), ("BioProject", "BioProject"), ("Text Word", "Text Word")]}[db]
            while True:
                labels = [f"{n} [{f}]" for n, f in common] + ["Other field (choose from the full index list)",
                                                              "Done"]
                i = ui.choose("Restrict by", labels)
                if i == len(labels) - 1:
                    break
                if i == len(labels) - 2:
                    flds, _ = entrez.fields(db)
                    j = ui.choose("Field", [f"{f['name']:<6} {f['fullname']} — {f['description'][:50]}"
                                            for f in flds])
                    field = flds[j]["fullname"]
                else:
                    field = common[i][1]
                hint = {"Strategy": "e.g. rna seq", "Platform": "e.g. illumina", "Layout": "paired or single",
                        "Organism": "e.g. Escherichia coli", "Publication Date": 'e.g. "2020"[PDAT] : "2026"[PDAT]',
                        "DataSet Type": "e.g. expression profiling by high throughput sequencing"}.get(field, "")
                val = ui.ask(f"  {field} value" + (f" ({hint})" if hint else ""), allow_empty=True, default="")
                if val:
                    parts.append((val, field))
        term = entrez.build_term(parts)
        if not term:
            ui.warn("empty query")
            return None
        ui.info(f"query: {term}")
        return term

    def _geo_results(self, p, term):
        start, page = 0, 10
        while True:
            ui.running("Searching GEO...")
            count, rows, translation = entrez.geo_series(term, retmax=page, retstart=start)
            if not rows:
                ui.warn(f"no GEO series found ({count} hits). NCBI read the query as: {translation}")
                return False
            ui.section(f"GEO SERIES {start + 1}-{start + len(rows)} of {count}")
            ui.table([(r["accession"], r["organism"], r["samples"], r["date"], r["title"]) for r in rows],
                     ["Accession", "Organism", "Samples", "Date", "Title"], max_col=46)
            opts = [f"{r['accession']}  {r['title'][:60]}" for r in rows]
            extra = (["Next page"] if start + page < count else []) + \
                    (["Previous page"] if start else []) + ["New search"]
            i = ui.choose("Select a dataset (or navigate)", opts + extra)
            if i < len(rows):
                r = rows[i]
                ui.section(f"{r['accession']} — {r['title']}")
                ui.kv([("Organism", r["organism"]), ("Samples", r["samples"]), ("Type", r["type"]),
                       ("Released", r["date"]), ("BioProject", r["bioproject"])])
                if r["summary"]:
                    print("\n  " + r["summary"].replace("\n", " ")[:400] + "...")
                if not ui.ask_yes_no(f"Use {r['accession']} for this project?", default=True):
                    continue
                self._public_from_accessions(p, [(r["accession"], "geo_series")], "geo")
                return True
            choice = extra[i - len(rows)]
            if choice == "Next page":
                start += page
            elif choice == "Previous page":
                start = max(0, start - page)
            else:
                return False

    def _sra_results(self, p, term):
        ui.running("Searching SRA...")
        count, rows = entrez.runinfo(term, retmax=300)
        if not rows:
            ui.warn(f"no SRA runs found ({count} hits)")
            return False
        if count > len(rows):
            ui.warn(f"{count:,} runs match; showing the first {len(rows)} — add filters to narrow the search")
        ui.section(f"SRA RUNS ({len(rows)} shown)")
        ui.table([(r["Run"], r.get("ScientificName", ""), r.get("LibraryStrategy", ""), r.get("LibraryLayout", ""),
                   f"{int(r['spots']):,}" if r.get("spots", "").isdigit() else "?",
                   r.get("size_MB", ""), r.get("SampleName", "") or r.get("Experiment", ""))
                  for r in rows[:50]],
                 ["Run", "Organism", "Strategy", "Layout", "Spots", "MB", "Sample"], max_col=34)
        if len(rows) > 50:
            ui.info(f"({len(rows) - 50} further runs not shown; refine the query or pick a BioProject)")
        idx = ui.choose_many("Select runs to use", [f"{r['Run']}  {r.get('SampleName', '')}" for r in rows])
        chosen = [rows[i]["Run"] for i in idx]
        if not chosen:
            return False
        ui.info(f"selected {len(chosen)} run(s)")
        self._public_from_accessions(p, [(a, "run") for a in chosen], "sra")
        return True

    def _public(self, p, kind):
        label = {"sra": "SRA run/experiment/study (SRR/SRX/SRP/PRJNA...)", "geo": "GEO series (GSE...)",
                 "ena": "ENA run/experiment/study (ERR/SRR/PRJEB/PRJNA...)"}[kind]
        accs = ui.ask(f"{label}; separate multiple with spaces or commas", validator=V.accession_list)
        if kind == "geo" and any(k != "geo_series" for _, k in accs):
            raise ValueError("enter GEO series accessions (GSE...) for this option")
        if kind != "geo" and any(k.startswith("geo") for _, k in accs):
            raise ValueError("GEO accessions belong to option 2")
        return self._public_from_accessions(p, accs, kind)

    def _public_from_accessions(self, p, accs, kind):
        route = "sra" if kind == "sra" else self.cfg["download"]["source_preference"]
        ui.running("Retrieving metadata (ENA Portal / NCBI GEO)...")
        runs, titles = data_manager.resolve_public(accs, route)
        data_manager.show_public(runs, titles)
        print()
        idx = ui.choose_many("Select runs to include", [f"{r['run_accession']}  "
                                                       f"{r.get('_geo', {}).get('title') or r.get('sample_title', '')}"
                                                       for r in runs])
        runs = [runs[i] for i in idx]
        sc = [r for r in runs if data_manager.single_cell_reason(r)]
        if sc:
            ui.section("SINGLE-CELL DATA DETECTED")
            print(f"  {len(sc)} of the {len(runs)} selected run(s) are single-cell RNA-seq, e.g. "
                  f"{sc[0]['run_accession']}: {data_manager.single_cell_reason(sc[0])}.\n"
                  "  This pipeline is for BULK RNA-seq. Single-cell reads carry cell barcodes and UMIs that\n"
                  "  HISAT2/featureCounts/DESeq2 cannot use, so the results would be wrong. Analyse them with a\n"
                  "  single-cell tool (Cell Ranger, STARsolo or alevin-fry) instead.")
            runs = [r for r in runs if r not in sc]
            if not runs:
                raise PipelineError("all selected runs are single-cell RNA-seq; nothing was added",
                                    remedy="choose a bulk RNA-seq dataset (library source TRANSCRIPTOMIC)")
            if not ui.ask_yes_no(f"Continue with only the {len(runs)} bulk run(s)?", default=False):
                raise PipelineError("data selection cancelled (single-cell runs)")
        total = sum(f[2] or 0 for r in runs for f in r.get("_files", [])) / 1e9
        ui.info(f"{len(runs)} run(s), approx. {total:.1f} GB of compressed FASTQ")
        mode = ui.choose("Download scope", ["Full data (for real analysis)",
                                            "Pilot subset: first N reads per run (TESTING ONLY; recorded in manifest)"])
        cfg = p.config()
        if mode == 1:
            n = ui.ask("Reads per run", default="500000", validator=lambda v: V.positive_int(v, "reads", 1000))
            cfg["download"]["max_reads"] = n
            ui.warn("PILOT MODE: results from a read subset are for testing only")
        else:
            cfg["download"]["max_reads"] = 0
        p.save_config(cfg)
        data_manager.register_public(p, runs, "sra" if route == "sra" else "ena")
        p.state["data_source"] = kind
        p.state["accessions"] = [a for a, _ in accs]
        p.save()
        ui.ok(f"registered {len(runs)} run(s); download happens in the DATA DOWNLOAD step")

    def _local(self, p):
        print("Enter FASTQ files or directories, one per line (blank line to finish).")
        paths = []
        while True:
            v = ui.ask("  path", allow_empty=True, default="")
            if not v:
                break
            paths.append(v)
        if not paths:
            raise ValueError("no paths entered")
        samples = data_manager.pair_files(data_manager.find_fastqs(paths))
        mode = ["symlink", "copy"][ui.choose("Import mode", ["Symlink (no duplication; recommended)",
                                                             "Copy into project (uses extra disk)"])]
        self._confirm_local(p, samples, mode, "local")

    def _sheet(self, p):
        path = ui.ask("Sample sheet", validator=lambda v: str(V.existing_file(v)))
        samples, groups = samplesheet.read(path)
        mode = ["symlink", "copy"][ui.choose("Import mode", ["Symlink (no duplication; recommended)",
                                                             "Copy into project (uses extra disk)"])]
        self._confirm_local(p, samples, mode, "local")
        p.state["sheet_groups"] = groups or None
        p.save()
        if groups:
            ui.info("the columns " + ", ".join(next(iter(groups.values()))) + " will be shown to you again when the "
                    "groups are confirmed")

    def _edit_samples(self, samples):
        """Correct a sample list by keyboard. Returns the list, or raises ValueError when it was given up."""
        while True:
            c = ui.choose("CORRECT THE SAMPLE LIST", [
                "Change the name of a sample", "Say which runs belong to the same biological sample",
                "Leave samples out", "Write the list to a sheet, to correct it in a spreadsheet program",
                "The list is correct now", "Give up this list"], default=4)
            if c == 4:
                return samples
            if c == 5:
                raise ValueError("the sample list was not accepted; files are paired by names such as "
                                 "<sample>_R1.fastq.gz and <sample>_R2.fastq.gz, or by a sample sheet")
            if c == 3:
                target = ui.ask("Name of the new sheet", default=str(Path.cwd() / "samples.tsv"))
                ui.ok(f"written: {samplesheet.write(target, samples)}")
                raise ValueError("correct the sheet, save it, then choose 7 (sample sheet)")
            names = [f"{s['id']}  ({s['r1'].name}; biological sample {s['bio_unit']})" for s in samples]
            if c == 0:
                s = samples[ui.choose("Which sample?", names)]
                used = {x["id"].casefold() for x in samples if x is not s}

                def free(v, used=used):
                    v = V.sample_name(v)
                    if v.casefold() in used:
                        raise ValueError("this name is used already (capital and small letters count as the same)")
                    return v
                old, s["id"] = s["id"], ui.ask("New name", default=s["id"], validator=free)
                if s["bio_unit"] == old:
                    s["bio_unit"] = s["id"]
            elif c == 1:
                print(ui.fill("Runs of one biological sample are the same animal, plant or culture sequenced more than "
                              "once. Their reads are added together. Do not join different individuals."))
                idx = ui.choose_many("Runs of one biological sample", names)
                unit = ui.ask("Name of this biological sample", default=samples[idx[0]]["bio_unit"],
                              validator=V.sample_name)
                for i in idx:
                    samples[i]["bio_unit"] = unit
            else:
                idx = set(ui.choose_many("Leave out", names))
                if len(idx) == len(samples):
                    ui.error("at least one sample is needed")
                    continue
                samples = [s for i, s in enumerate(samples) if i not in idx]
            self._show_samples(samples)

    def _show_samples(self, samples):
        ui.section("DETECTED SAMPLES")
        ui.table([(s["id"], s["bio_unit"], s["r1"].name, s["r2"].name if s["r2"] else "-") for s in samples],
                 ["Sample", "Biological sample", "R1", "R2"])
        units = {}
        for s in samples:
            units.setdefault(s["bio_unit"], []).append(s["id"])
        ui.info(f"{len(samples)} sample(s), {'paired-end' if samples[0]['r2'] else 'single-end'}")
        for u, ids in units.items():
            if len(ids) > 1:
                ui.warn(f"{', '.join(ids)} are taken as one biological sample ({u}); their reads are added together")

    def _confirm_local(self, p, samples, mode, source):
        self._show_samples(samples)
        while not ui.ask_yes_no("Is this sample list and read type correct?", default=True):
            samples = self._edit_samples(samples)
        if source == "existing":
            for s in samples:
                p.add_sample(s["id"], source="local", layout="PAIRED" if s["r2"] else "SINGLE", bio_unit=s["bio_unit"],
                             r1=p.rel(s["r1"]), r2=p.rel(s["r2"]) if s["r2"] else None)
            p.state["read_type"] = "paired" if samples[0]["r2"] else "single"
        else:
            data_manager.import_local(p, samples, mode)
        p.state["data_source"] = "local"
        p.save()
        ui.ok(f"{len(samples)} sample(s) registered ({mode})")

    # ------------------------------------------------------------------ references
    def select_reference(self, p):
        cat = C.load_catalog()
        ui.header("REFERENCE DATABASE SETUP")
        hint = p.state.get("organism_hint")
        if hint:
            ui.info(f"public metadata organism: {hint}")
        orgs = list(cat["organisms"])
        pcfg = p.config()
        org_default = orgs.index(pcfg["organism"]) if pcfg.get("organism") in orgs else \
            (len(orgs) + 1 if pcfg.get("organism") == "custom" else None)
        oi = ui.choose("Organism", [f"{k} ({v['scientific_name']})" for k, v in cat["organisms"].items()]
                       + ["Search NCBI for ANY organism (downloads genome + annotation)",
                          "Custom organism (local genome FASTA + GTF)"], default=org_default)
        if oi == len(orgs):
            ref = self._ncbi_reference(p)
            ref["store"] = str(reference_manager.store_dir(p.config(), ref))
            return self._finish_reference(p, ref)
        if oi < len(orgs):
            org = orgs[oi]
            sci = cat["organisms"][org]["scientific_name"]
            if hint and hint.lower() != sci.lower():
                ui.warn(f"selected organism {sci} differs from the data's organism {hint}")
                if not ui.ask_yes_no("Continue with this mismatch?", default=False):
                    return self.select_reference(p)
        else:
            org = None
        options = ["GENCODE", "Ensembl", "NCBI RefSeq", "UCSC", "Custom local genome + GTF", "Existing reference/index",
                   "Search NCBI for this organism"]
        src_key = {0: "gencode", 1: "ensembl", 2: "refseq", 3: "ucsc"}
        src_default = {"gencode": 0, "ensembl": 1, "refseq": 2, "ucsc": 3, "custom": 4, "existing": 5}.get(
            pcfg.get("reference_source"))
        si = ui.choose("Reference source", options, default=src_default) if org else 4
        if si < 4:
            pk = {k: v for k, v in reference_manager.packages_for(cat, org).items() if v["source"] == src_key[si]}
            if not pk:
                ui.warn(f"no {options[si]} package configured for {org}; add one to config/reference_catalog.yaml "
                        "or use a custom reference")
                return self.select_reference(p)
            keys = list(pk)
            ki = ui.choose("Available packages", [f"{k}: {v['assembly']} / {v['annotation_release']}" for k, v in pk.items()])
            pkg = pk[keys[ki]]
            ref = {"id": keys[ki], "kind": "catalog", "package": pkg, "organism": org, "source": pkg["source"],
                   "assembly": pkg["assembly"], "annotation_assembly": pkg["assembly"],
                   "annotation_release": pkg["annotation_release"],
                   "label": f"{pkg['assembly']} / {pkg['annotation_release']}"}
            self._show_package(pkg)
        elif si == 5:
            ref = self._existing_reference(org)
        elif si == 6:
            ref = self._ncbi_reference(p, cat["organisms"].get(org, {}).get("scientific_name", org))
        else:
            ref = self._custom_reference(org)
        ref["store"] = str(reference_manager.store_dir(p.config(), ref))
        return self._finish_reference(p, ref)

    def _finish_reference(self, p, ref):
        store_state = "prepared (will be revalidated)" if (Path(ref["store"]) / "reference_manifest.yaml").exists() \
            else "not yet prepared"
        ui.kv([("Reference", ref["label"]), ("Stored in", ref["store"]), ("Status", store_state)])
        if not ui.ask_yes_no("Use this reference for the project?", default=True):
            return self.select_reference(p)
        old = p.state.get("reference")
        if old and old.get("id") != ref["id"]:
            ui.warn("reference changed: alignment and all downstream stages will be re-run")
            workflow.Checkpoints(p).invalidate("reference_ready", "reference changed by user")
        p.state["reference"] = ref
        p.save()
        ui.ok(f"reference selected: {ref['label']}")

    def _ncbi_reference(self, p, default_query=None):
        """Search NCBI Datasets for any organism and build a downloadable reference package."""
        default_query = default_query or p.state.get("organism_hint")
        while True:
            q = ui.ask("Organism name, strain or taxid (e.g. 'Escherichia coli UTI89', 'Danio rerio', 7955)",
                       default=default_query)
            ui.running(f"Searching NCBI assemblies for {q!r}...")
            recs = reference_manager.search_ncbi(q, limit=8, reference_only=True)
            if not recs:
                recs = reference_manager.search_ncbi(q, limit=12, reference_only=False)
            recs = [r for r in recs if r["annotation"]] or recs
            recs.sort(key=lambda r: (not r["accession"].startswith("GCF"), r["level"] != "Complete Genome"))
            if not recs:
                ui.warn(f"no assemblies found for {q!r}")
                if not ui.ask_yes_no("Search again?", default=True):
                    raise UserAbort("no reference chosen")
                continue
            ui.section(f"NCBI ASSEMBLIES for {q!r}")
            ui.table([(r["accession"], r["assembly_name"], r["organism"] + (f" ({r['strain']})" if r["strain"] else ""),
                       r["level"], f"{r['genome_bp'] / 1e6:.1f}", r["annotation"] or "NO ANNOTATION")
                      for r in recs],
                     ["Accession", "Assembly", "Organism", "Level", "Mb", "Annotation"], max_col=42)
            i = ui.choose("Which assembly?", [f"{r['accession']}  {r['assembly_name']}  {r['organism']}" for r in recs]
                          + ["Search again"])
            if i == len(recs):
                default_query = q
                continue
            rec = recs[i]
            if not rec["annotation"]:
                ui.error("this assembly has no NCBI annotation (no GTF) — gene counting needs one")
                continue
            ui.running("Checking that the annotation file exists on the NCBI FTP site...")
            if not reference_manager.annotation_available(rec):
                ui.error("NCBI does not publish a GTF for this assembly; choose another one")
                continue
            pkg = reference_manager.ncbi_package(rec)
            self._show_package(pkg)
            return {"id": rec["accession"].replace(".", "_") + "_" + re.sub(r"[^A-Za-z0-9]", "", rec["assembly_name"]),
                    "kind": "catalog", "package": pkg, "organism": rec["organism"], "source": pkg["source"],
                    "assembly": rec["assembly_name"], "annotation_assembly": rec["assembly_name"],
                    "annotation_release": pkg["annotation_release"], "accession": rec["accession"],
                    "label": f"{rec['organism']} {rec['assembly_name']} ({rec['accession']})"}

    def _show_package(self, pkg):
        ui.section("REFERENCE PACKAGE")
        ui.kv([("Assembly", pkg["assembly"]), ("Annotation", pkg["annotation_release"]),
               ("Genome FASTA", f"{pkg['genome']['url']}  (~{pkg['genome']['approx_size_gb']} GB)"),
               ("Annotation GTF", f"{pkg['annotation']['url']}  (~{pkg['annotation']['approx_size_gb']} GB)"),
               ("Checksum", pkg.get("checksum", {}).get("type", "none")),
               ("HISAT2 index (built locally)", f"~{pkg.get('index_approx_size_gb', '?')} GB")])
        ui.info("Files are downloaded only when the REFERENCE PREPARATION step runs (you will confirm again).")

    def _custom_reference(self, org):
        fasta = ui.ask("Genome FASTA (.fa/.fasta[.gz])", validator=lambda v: str(V.existing_file(v)))
        gtf = ui.ask("Annotation GTF (.gtf[.gz])", validator=lambda v: str(V.existing_file(v)))
        return self._describe_custom(fasta, gtf, org)

    def _describe_custom(self, fasta, gtf, org, default_name=None):
        organism = org or ui.ask("Organism name (e.g. Arabidopsis_thaliana)", default=default_name,
                                 validator=V.project_name)
        ga = ui.ask("Genome assembly name (e.g. TAIR10)", validator=V.project_name)
        aa = ui.ask("Assembly the annotation was made for", default=ga, validator=V.project_name)
        rel = ui.ask("Annotation release/version", default="unknown")
        override = False
        if reference_manager._norm(ga) != reference_manager._norm(aa):
            ui.error(f"genome assembly {ga} and annotation assembly {aa} differ — coordinates will not match")
            if ui.ask("Type OVERRIDE to continue anyway (NOT recommended), or press Enter to cancel",
                      default="", allow_empty=True) != "OVERRIDE":
                raise UserAbort("incompatible reference rejected")
            override = True
        ref = {"id": reference_manager.custom_id(fasta, gtf), "kind": "custom", "fasta": fasta, "gtf": gtf,
               "organism": organism, "source": "custom", "assembly": ga, "annotation_assembly": aa,
               "annotation_release": rel, "label": f"{organism} {ga} / {rel} (custom)",
               "override_compatibility": override}
        return ref

    def _existing_reference(self, org, store_root=None):
        """Offer references already on disk: prepared ones (with a manifest) and plain FASTA+GTF folders."""
        store = Path(os.path.expanduser(store_root or self.cfg["reference_store"]))
        found = reference_manager.scan_store(store)
        labels = [f"[{'ready' if f['indexed'] else 'needs index'}] {f['label']}" for f in found]
        if not found:
            ui.info(f"no references found in {store}")
        i = ui.choose(f"References already on disk ({store})",
                      labels + ["Look in another folder", "Give paths manually (FASTA + GTF, optional index)"])
        if i == len(found):
            other = ui.ask("Folder to scan", validator=lambda v: str(V.existing_dir(v)))
            return self._existing_reference(org, other)
        if i < len(found):
            f = found[i]
            if f["kind"] == "prepared":
                m = f["manifest"]
                return {"id": f["dir"].name, "kind": "existing", "organism": m.get("organism"),
                        "source": m.get("source"), "assembly": m.get("genome_assembly"),
                        "annotation_assembly": m.get("annotation_assembly"),
                        "annotation_release": m.get("annotation_release"), "label": m.get("label"),
                        "fasta": m["genome"]["path"], "gtf": m["annotation"]["path"]}
            fasta, gtf = f["fasta"], f["gtf"]
            if len(f.get("fastas", [])) > 1:
                fasta = f["fastas"][ui.choose("Which genome FASTA?", [x.name for x in f["fastas"]])]
            if len(f.get("gtfs", [])) > 1:
                gtf = f["gtfs"][ui.choose("Which annotation GTF?", [x.name for x in f["gtfs"]])]
            ui.info(f"using {fasta.name} + {gtf.name} from {f['dir']}")
            return self._describe_custom(str(fasta), str(gtf), org, default_name=f["dir"].name)
        ref = self._custom_reference(org)
        prefix = ui.ask("HISAT2 index prefix (path without .1.ht2), or blank to build one",
                        allow_empty=True, default="",
                        validator=lambda v: v if not v or reference_manager.index_files(Path(os.path.expanduser(v)))
                        else (_ for _ in ()).throw(ValueError("no .1.ht2 ... .8.ht2 files found for this prefix")))
        if prefix:
            ref["external_index"] = str(Path(os.path.expanduser(prefix)).resolve())
        return ref

    def optional_databases(self, p):
        alignment.show_aligners()
        ui.section("DATABASES")
        print("PRIMARY DATABASES (required)\n  Genome FASTA\n  Gene annotation GTF\n  Transcript annotation (from GTF)")
        print("\nOPTIONAL DATABASES (only if you request them)\n  Gene ID annotation (Bioconductor OrgDb)\n"
              "  GO (clusterProfiler)\n  Reactome (ReactomePA; human/mouse)")
        cfg = p.config()
        if ui.ask_yes_no("Enable optional GO/Reactome enrichment after DESeq2?", default=False):
            cfg["annotation"]["enabled"] = True
            cfg["annotation"]["go"] = ui.ask_yes_no("  GO biological process enrichment?", True)
            cfg["annotation"]["reactome"] = ui.ask_yes_no("  Reactome pathway enrichment?", False)
            ui.info("Required R packages (~0.3–0.5 GB) can be installed from main menu 4 when needed.")
        p.save_config(cfg)

    def select_samples(self, p):
        if len(p.samples) < 2:
            return
        c = ui.choose("SAMPLES TO PROCESS", ["All samples", "Selected samples (debugging/testing)"])
        if c == 0:
            p.state["selected_samples"] = None
        else:
            ids = list(p.samples)
            idx = ui.choose_many("Samples", ids)
            p.state["selected_samples"] = [ids[i] for i in idx]
        p.save()

    # ------------------------------------------------------------------ 2. resume
    def pick_project(self):
        projects = Project.list_projects(self.projects_dir)
        opts = [f"{d.name}" for d in projects] + ["Enter a project path"]
        i = ui.choose("PROJECTS", opts)
        if i == len(projects):
            return ui.ask("Project directory", validator=lambda v: str(V.existing_dir(v)))
        return projects[i]

    def resume_project(self, root=None):
        p = self.open_project(root or self.pick_project())
        try:
            self.project_menu(p)
        finally:
            p.unlock()

    def project_menu(self, p):
        while True:
            ctx = self.context(p)
            dashboard.show(ctx)
            c = ui.choose(f"PROJECT: {p.name}", PROJECT_MENU, groups={0: "Work", 2: "Inputs", 7: "Other", 10: "Look and share"})
            if c == 9:
                return
            try:
                self.failed = False
                self.project_action(p, ctx, c)
            except UserAbort as e:
                if str(e) == "input closed":
                    raise
                ui.info(f"back at the project menu ({e})")
            except PipelineError as e:
                self.failed = True               # a script that ends after this gets exit code 1
                ui.explain_failure(e)
                p.reload()
            except OSError as e:
                self.failed = True
                ui.explain_failure(file_problem(e))
                p.reload()
            except Terminated:
                raise
            except KeyboardInterrupt:
                print()
                ui.info("interrupted: nothing further was accepted; you are back at the project menu")
                p.reload()

    def project_action(self, p, ctx, c):
        if c == 0:
            self.ensure_inputs(p)
            workflow.run_pipeline(self.context(p))
        elif c == 1:
            i = ui.choose("Stage", [s.title for s in workflow.STAGES])
            st = workflow.STAGES[i]
            force = set()
            if ctx.cp.exists(st.key):
                dashboard.show_affected(ctx, [st.key], "STEPS THAT USE THIS RESULT")
                ui.info("'Run again' repeats the whole step and reuses nothing. 'Continue pipeline' instead only "
                        "completes what is missing or changed, and keeps samples that are verified.")
                if not ui.ask_yes_no(f"Run '{st.title}' again from the start? (later steps are repeated only if "
                                     "the result changes)", True):
                    ui.info("nothing was changed")
                    return
                force = {st.key}
            workflow.run_pipeline(self.context(p), from_stage=st.key, force=force)
        elif c == 2:
            self.select_samples(p)
        elif c == 3:
            self.samples_menu(p)
        elif c == 4:
            if p.samples:
                self.replace_data(p)
            else:
                self.choose_data(p)
        elif c == 5:
            if dashboard.show_affected(ctx, ["reference_ready"], "ANOTHER REFERENCE CHANGES") and not ui.ask_yes_no(
                    "Choose another reference?", True):
                ui.info("nothing was changed")
                return
            self.select_reference(p)
        elif c == 6:
            dashboard.show_affected(ctx, ["design_confirmed"], "OTHER GROUPS CHANGE")
            # the confirmed design stays in force until another one is confirmed
            workflow.run_pipeline(self.context(p), from_stage="design_confirmed", only="design_confirmed",
                                  force={"design_confirmed"})
        elif c == 7:
            self.cleanup(ctx)
        elif c == 8:
            self.dry_run(p)
        elif c == 10:
            dashboard.show_steps(ctx)
        elif c == 11:
            self.show_report(p)
        elif c == 12:
            dashboard.show_compare(p)
        elif c == 13:
            kind = ["results", "project"][ui.choose("BUNDLE", [
                "Results for sharing or publication (without folder names of this computer)",
                "The whole project, to continue it on another computer"], default=0)]
            target = ui.ask("Name of the bundle", default=str(p.root.parent / f"{p.name}_{kind}.zip"))
            self.export(p, target, kind)
        elif c == 14:
            overall, rows, pending = project_health.check(p.root)
            project_health.show(p.root, overall, rows, pending)
        elif c == 15:
            from . import sensitivity
            sensitivity.run(ctx, list(sensitivity.RULES)[ui.choose("LOW-COUNT FILTER", [
                f"{x[0].upper()}{x[1:]}" for x in sensitivity.RULES.values()], default=0)])

    def show_report(self, p):
        r = p.path("reports", "final_pipeline_report.html")
        if not r.is_file():
            ui.info("there is no report yet; it is written by the last step")
            return
        state = dashboard.steps(self.context(p))[-1]["state"]
        if state != "verified":
            ui.warn(f"this report is out of date ({state}): something it depends on has changed")
        self.open_file(r)

    def open_file(self, path):
        opener = shutil.which("wslview") or shutil.which("xdg-open")
        ui.info(f"report: {path}")
        if opener and ui.ask_yes_no("Open it in the browser?", True):
            subprocess.Popen([opener, str(path)], stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                             stderr=subprocess.DEVNULL)
        elif not opener:
            ui.info("open this file in a browser")

    def ensure_inputs(self, p):
        """A project must have usable samples and a reference before the pipeline can run: fix what is missing."""
        if p.samples and not p.active_samples():
            ui.section("NO USABLE SAMPLES")
            rows = [(s, r.get("status"), r.get("failed_stage") or "", (r.get("fail_reason") or "")[:70])
                    for s, r in p.samples.items()]
            ui.table(rows[:20], ["Sample", "Status", "Failed at", "Reason"], max_col=70)
            if len(rows) > 20:
                print(f"  ... and {len(rows) - 20} more")
            c = ui.choose("What would you like to do?",
                          ["Retry these samples (the failed step runs again)",
                           "Replace them with a different data source",
                           "Return to the project menu"])
            if c == 2:
                raise UserAbort("no usable samples")
            if c == 0:
                for rec in p.samples.values():
                    if rec.get("status") in ("FAILED", "EXCLUDED"):
                        rec.update(status="OK", fail_reason=None)
                        rec.pop("failed_stage", None)
                p.state["selected_samples"] = None
                p.save()
                ui.ok("samples re-included; the pipeline will retry them")
            else:
                self.replace_data(p)
        sc = data_manager.single_cell_samples(p, p.active_samples())
        if sc:
            first = next(iter(sc))
            ui.section("SINGLE-CELL DATA IN THIS PROJECT")
            print(f"  {len(sc)} sample(s) are single-cell RNA-seq (e.g. {first}: {sc[first]}).\n"
                  "  This bulk pipeline cannot analyse them correctly; they need a single-cell tool\n"
                  "  (Cell Ranger, STARsolo or alevin-fry).")
            if ui.choose("What would you like to do?", ["Replace them with a different (bulk) data source",
                                                         "Return to the project menu"]) == 1:
                raise UserAbort("single-cell samples kept")
            self.replace_data(p)
        if not p.samples:
            ui.warn("this project has no samples yet — choose a data source now")
            self.choose_data(p)
        if not p.state.get("reference"):
            ui.warn("this project has no reference genome yet — choose one now")
            self.select_reference(p)

    def replace_data(self, p):
        """Forget the registered samples (files on disk are kept) so a new data source can be chosen."""
        cp = workflow.Checkpoints(p)
        done = [s.key for s in workflow.STAGES if cp.exists(s.key) and s.key != "reference_ready"]
        if done and not ui.ask_yes_no(f"{len(done)} completed step(s) depend on the current samples and will be "
                                      "re-run with the new data. Continue?", default=False):
            raise UserAbort("data source kept")
        # the present records stay valid until new reads were really chosen
        before, n = json.loads(json.dumps(p.state)), len(p.samples)
        for k in ("samples", "accessions"):
            p.state[k] = {} if k == "samples" else []
        for k in ("data_source", "read_type", "organism_hint", "selected_samples", "qc_decision",
                  "strandedness", "design", "design_draft", "count_units", "count_unit_runs", "sheet_groups",
                  "library_declaration"):
            p.state[k] = None
        try:
            self.choose_data(p)
        except BaseException:
            p.state = before
            p.save()
            ui.info("the earlier samples were kept")
            raise
        for key in done:
            cp.invalidate(key, "data source replaced")
        p.log_event(f"data source replaced ({n} sample record(s) removed; files kept)")
        ui.ok(f"removed {n} earlier sample record(s); downloaded files were kept on disk")

    def samples_menu(self, p):
        rows = [(s, r.get("status"), r.get("failed_stage") or "", (r.get("fail_reason") or "")[:60])
                for s, r in p.samples.items()]
        ui.table(rows, ["Sample", "Status", "Failed at", "Reason"])
        bad = [s for s, r in p.samples.items() if r.get("status") in ("FAILED", "EXCLUDED")]
        if bad and ui.ask_yes_no("Re-include FAILED/EXCLUDED samples (after you fixed the cause)?", False):
            idx = ui.choose_many("Samples to re-include", bad)
            for i in idx:
                rec = p.samples[bad[i]]
                rec.update(status="OK", fail_reason=None)
                rec.pop("failed_stage", None)
            p.save()
            ui.ok("samples re-included; affected stages will re-run")
        good = [s for s, r in p.samples.items() if r.get("status") == "OK"]
        if good and ui.ask_yes_no("Exclude samples from the analysis?", False):
            idx = ui.choose_many("Samples to exclude", good)
            for i in idx:
                p.samples[good[i]].update(status="EXCLUDED", fail_reason="excluded by user")
            p.save()

    def cleanup(self, ctx):
        if ctx.cfg.get("storage", {}).get("cleanup_intermediates") == "never":
            ui.info("cleanup disabled by config (storage.cleanup_intermediates: never)")
            return
        cands = storage.cleanup_candidates(ctx.project, ctx.cp)
        if not cands:
            ui.info("no removable intermediate files (raw data, references and BAMs are never offered)")
            return
        ui.section("REMOVABLE INTERMEDIATES (downstream outputs validated)")
        for i, (f, why) in enumerate(cands, 1):
            size = sum(x.stat().st_size for x in ([f] if f.is_file() else f.rglob("*")) if x.is_file()) / 1e9
            print(f"  {i}. {ctx.project.rel(f)}  ({size:.2f} GB) — {why}")
        idx = ui.choose_many("Remove which", [ctx.project.rel(f) for f, _ in cands])
        if not ui.ask_yes_no(f"Permanently delete {len(idx)} item(s)?", False):
            return
        cleaned = ctx.project.state.setdefault("cleaned_files", [])
        for i in idx:
            f = cands[i][0]
            if f.is_symlink() or not f.resolve().is_relative_to(ctx.project.root):
                ui.warn(f"{ctx.project.rel(f)} is a link or lies outside this project; not deleted")
                continue
            if f.is_dir():
                shutil.rmtree(f)
            else:
                f.unlink()
            cleaned.append(ctx.project.rel(f))
        ctx.project.save()
        ui.ok("cleanup done (recorded in project.json)")

    def dry_run(self, p):
        prev = runner.DRY_RUN
        runner.DRY_RUN = True
        self.args.dry_run = True
        try:
            ui.header("DRY RUN", "commands are displayed, nothing is executed")
            ctx = self.context(p)
            system_check.display(ctx.sysinfo)
            crit, warns = system_check.assess(ctx.sysinfo, cfg=ctx.cfg)
            for w in warns:
                ui.warn(w)
            for c in crit:
                ui.error(c)
            self.check_dependencies(quiet=True)
            for i, st in enumerate(workflow.STAGES, 1):
                s, why = workflow.stage_status(ctx, st)
                if s == "VALID":
                    ui.skipped(f"STEP {i}: {st.title} (complete)")
                    continue
                ui.section(f"STEP {i}: {st.title}")
                ov = st.overview(ctx)
                if ov:
                    ui.kv(ov, indent=2)
                est = st.estimate_gb(ctx)
                if est:
                    ui.info(f"estimated new storage: {est:.1f} GB")
                for pr in st.check_inputs(ctx):
                    ui.warn(pr)
                try:
                    st.execute(ctx)
                except (PipelineError, KeyError, TypeError, FileNotFoundError) as e:
                    ui.info(f"further commands depend on outputs of earlier steps ({type(e).__name__}: {e})")
                    break
        finally:
            runner.DRY_RUN = prev
            self.args.dry_run = prev

    # ------------------------------------------------------------------ 3. validate
    def validate_project(self):
        p = Project.open(self.pick_project())
        ui.info("reading every recorded file and repeating the checks of each step (nothing is changed)")
        overall, rows, pending = project_health.check(p.root)
        project_health.show(p.root, overall, rows, pending)
        if any("--relink" in r[3] for r in rows) and ui.ask_yes_no(
                "Were the files outside the project moved, and do you want to give their new place?", False):
            old = ui.ask("Folder where they were", allow_empty=False)
            self.relink(p, old, ui.ask("Folder where they are now", allow_empty=False))
        if not p.path("checkpoints", "fastq_verified.json").exists() or not os.access(p.root, os.W_OK):
            return
        p = self.open_project(p.root)
        try:
            ctx = self.context(p)
            if ctx.cp.exists("fastq_verified") and ui.ask_yes_no(
                    "Also re-read every FASTQ file end-to-end (slow for large data)?", False):
                cache = p.path("data", "metadata", "fastq_validation_cache.json")
                if cache.exists():
                    cache.rename(cache.with_suffix(".json.bak"))
                pairs = {s: p.fastqs(s, trimmed=False) for s in ctx.samples}
                rows = workflow.validate_fastqs(ctx, pairs, p.path("data", "metadata", "fastq_revalidation.tsv"),
                                                "validate")
                fails = workflow._failures_from_rows(rows)
                (ui.ok("all FASTQ files valid") if not fails else ui.error(f"FASTQ problems: {list(fails)}"))
        finally:
            p.unlock()

    def export(self, p, target, kind="results", include=(), yes=False):
        files, left = export.contents(p, kind, include)
        ui.section("BUNDLE")
        ui.kv([("Project", p.root), ("Kind", kind), ("Files", len(files)),
               ("Size before packing", f"{export.size(files) / 1e9:.2f} GB"), ("Bundle", target)])
        for x in left:
            ui.warn(f"not included: {x}")
        if kind == "project":
            ui.warn("this kind keeps folder names of this computer; use the kind 'results' for publication")
        if not yes and not ui.ask_yes_no("Write this bundle?", True):
            ui.info("nothing was written")
            return 0
        path, _, _ = export.write(p, target, kind, include)
        ui.ok(f"written and checked: {path} ({path.stat().st_size / 1e6:.1f} MB)")
        return 0

    def migrate(self, p, what):
        new, notes = migrations.pending(p.state)
        if what == "preview":
            for x in notes or ["the project file is up to date"]:
                print(f"  {x}")
            return 0
        if what == "undo":
            p.lock(prepare=False)
            try:
                ui.ok(f"the earlier project file is back; the newer one is kept as {p.rel(migrations.rollback(p))}")
            finally:
                p.unlock()
            return 0
        p.lock()
        p.unlock()
        ui.ok("the project file is up to date" + (f" ({len(notes)} change(s) made)" if notes else ""))
        return 0

    def relink(self, p, old, new, yes=False):
        """Point a project at files that were moved, after comparing them with their recorded checksums."""
        rows = relocate.plan(p, old, new)
        ui.section("MOVED FILES")
        base = os.path.abspath(os.path.expanduser(new))
        ui.info(f"new folder: {base}")
        ui.table([(os.path.relpath(b, base), s) for _, b, s in rows] or [("nothing in this project refers to the old folder", "-")],
                 ["New location", "Compared with the recorded checksum"], max_col=90)
        unknown = [r for r in rows if r[2] == relocate.UNKNOWN]
        bad = [r for r in rows if r[2] in (relocate.DIFFERENT, relocate.MISSING)]
        if not rows or bad:
            ui.error(f"{len(bad)} of {len(rows)} file(s) could not be confirmed; nothing was changed"
                     if rows else "nothing to change")
            return False
        if unknown:
            ui.warn(f"{len(unknown)} file(s) were recorded without a checksum by an older version, so it cannot be "
                    "shown that they are the same")
            if yes:
                ui.error("nothing was changed; run this without --yes to decide")
                return False
        question = "Are you sure that these are the same files, and record the new location?" if unknown else \
            f"All {len(rows)} are identical. Record the new location?"
        if not yes and not ui.ask_yes_no(question, False):
            ui.info("nothing was changed")
            return False
        p.lock()
        try:
            backup = relocate.apply(p, old, new, accept_unknown=bool(unknown))
        finally:
            p.unlock()
        ui.ok(f"new location recorded; the previous records are kept in {p.rel(backup)}")
        return True

    # ------------------------------------------------------------------ 4. dependencies
    def check_dependencies(self, quiet=False):
        tools = dependency_manager.detect_tools()
        r_info, r_pkgs = dependency_manager.detect_r(self.envs.rscript())
        if not quiet:
            dependency_manager.report(tools, r_info, r_pkgs)
        bad = dependency_manager.blocking(tools, r_info, r_pkgs)
        if bad:
            ui.warn(f"missing/unusable required software: {', '.join(bad)}")
        else:
            ui.ok("all required software detected")
        return not bad

    def manage_dependencies(self):
        from . import setup_runtime
        ui.header("SETUP AND REPAIR")
        ui.kv([("Conda/mamba", self.envs.conda_bin() or "not found"),
               ("Tools env", self.envs.prefix("tools") or f"{self.envs.names['tools']} (not created)"),
               ("R env", self.envs.prefix("r") or f"{self.envs.names['r']} (not created)")])
        tools = dependency_manager.detect_tools()
        r_info, r_pkgs = dependency_manager.detect_r(self.envs.rscript())
        dependency_manager.report(tools, r_info, r_pkgs)
        c = ui.choose("OPTIONS", ["Install missing components (asks before running anything)",
                                  "Install optional annotation packages (GO/Reactome, OrgDb)",
                                  "Export environment records (environment.yml, versions, system info)",
                                  "Return",
                                  "Install or repair all programs automatically (recommended; asks first)"])
        log = USER_STATE_DIR / "install.log"
        if c == 0:
            if dependency_manager.interactive_install(self.envs, tools, r_info, r_pkgs, log):
                self.envs = environment_manager.Environments(self.cfg)
                self.envs.activate()
                self.check_dependencies()
        elif c == 4 or (c == 1 and setup_runtime.active(self.cfg)):
            # an installation made by this program is replaced as a whole and tested, never changed in place
            setup_runtime.run(app=self, extras=True if c == 1 else None)
            self.envs = environment_manager.Environments(self.cfg)
            self.envs.activate()
        elif c == 1:
            cat = C.load_catalog()
            orgdbs = {k: v["bioc_orgdb"] for k, v in cat["organisms"].items() if v.get("bioc_orgdb")}
            i = ui.choose("Organism", list(orgdbs))
            pkgs = ["bioconductor-clusterprofiler", "bioconductor-" + orgdbs[list(orgdbs)[i]].lower(),
                    "bioconductor-reactomepa"]
            cmd = self.envs.install_commands("r", pkgs)
            print("Command that would be executed:\n  " + runner.fmt(cmd))
            if ui.ask_yes_no("Proceed? (~0.5 GB)", False):
                self.envs.run_install(cmd, log)
        elif c == 2:
            out = USER_STATE_DIR / "environment_export"
            files = self.envs.export(out, self.sysinfo())
            for f in files:
                ui.ok(str(f))

    # ------------------------------------------------------------------ 5. references
    def manage_references(self):
        ui.header("REFERENCE DATABASES")
        cat = C.load_catalog()
        ui.section("CATALOG (download on demand)")
        ui.table([(k, v["organism"], v["source"], v["assembly"], v["annotation_release"],
                   f"{v['genome']['approx_size_gb'] + v['annotation']['approx_size_gb']:.2f}")
                  for k, v in cat["packages"].items()], ["Package", "Organism", "Source", "Assembly", "Annotation", "GB"])
        store = Path(os.path.expanduser(self.cfg["reference_store"]))
        ui.section(f"PREPARED IN STORE ({store})")
        rows = []
        for d in sorted(store.glob("*")) if store.exists() else []:
            m = d / "reference_manifest.yaml"
            man = C.load_yaml(m) if m.exists() else {}
            idx = "valid" if reference_manager.index_files(d / "index" / "genome") else "missing"
            size = sum(f.stat().st_size for f in d.rglob("*") if f.is_file() and not f.is_symlink()) / 1e9
            rows.append((d.name, man.get("label", "(incomplete)"), idx, f"{size:.1f}"))
        ui.table(rows, ["ID", "Label", "HISAT2 index", "GB"])
        c = ui.choose("OPTIONS", ["Download and prepare a reference now (no project needed)",
                                  "Select/change the reference of a project",
                                  "Delete a prepared reference from the store", "Return"])
        if c == 0:
            self.prepare_reference_now()
        elif c == 1:
            p = self.open_project(self.pick_project())
            try:
                self.select_reference(p)
            finally:
                p.unlock()
        elif c == 2:
            self.delete_reference()

    def prepare_reference_now(self):
        """Download + validate + index a reference into the shared store, without creating a project."""
        cat = C.load_catalog()
        orgs = list(cat["organisms"])
        oi = ui.choose("Organism", [f"{k} ({v['scientific_name']})" for k, v in cat["organisms"].items()]
                       + ["Search NCBI for ANY organism", "Custom (local genome FASTA + GTF)"])
        if oi == len(orgs):
            ref = self._ncbi_reference_standalone()
        elif oi == len(orgs) + 1:
            ref = self._custom_reference(None)
        else:
            org = orgs[oi]
            pk = reference_manager.packages_for(cat, org)
            keys = list(pk)
            ki = ui.choose("Available packages",
                           [f"{k}: {v['assembly']} / {v['annotation_release']} ({v['source']})"
                            for k, v in pk.items()])
            pkg = pk[keys[ki]]
            self._show_package(pkg)
            ref = {"id": keys[ki], "kind": "catalog", "package": pkg, "organism": org, "source": pkg["source"],
                   "assembly": pkg["assembly"], "annotation_assembly": pkg["assembly"],
                   "annotation_release": pkg["annotation_release"],
                   "label": f"{pkg['assembly']} / {pkg['annotation_release']}"}
        ref["store"] = str(reference_manager.store_dir(self.cfg, ref))
        info = self.sysinfo(ref["store"])
        est = storage.estimate(None, "reference_ready", [], ref.get("package")) if ref.get("package") else 2.0
        ui.kv([("Reference", ref["label"]), ("Store", ref["store"]),
               ("Estimated storage", f"{est:.1f} GB"), ("Free disk", f"{info['disk_free_gb']} GB"),
               ("Threads", C.resolve_threads(self.cfg, info["cpu_cores"])), ("RAM", f"{info['ram_total_gb']} GB")])
        if not ui.ask_yes_no("Download and prepare it now? (this can take a long time for large genomes)",
                             default=True):
            return
        log_dir = Path.home() / ".rnaseq_pipeline"
        log_dir.mkdir(parents=True, exist_ok=True)
        cfg = C.deep_merge(self.cfg, {})
        manifest, prepared = reference_manager.prepare(
            ref, cfg, C.resolve_threads(cfg, info["cpu_cores"]),
            C.resolve_memory_gb(cfg, info["ram_total_gb"]), info["ram_available_gb"],
            log_dir / "reference_prepare.log",
            on_feature_type=lambda alt, why, counts: ui.ask_yes_no(
                f"Count '{alt}' features instead? (recorded in this reference's manifest)", default=True),
            confirm_ram=lambda need, avail: ui.ask_yes_no("Attempt the index build anyway?", default=False))
        ui.ok(f"reference ready: {ref['label']}")
        ui.info(f"stored in {ref['store']} — projects can now pick it under "
                "'Existing reference/index' without downloading again")

    def _ncbi_reference_standalone(self):
        class _Stub:
            state = {}

            @staticmethod
            def config():
                return self.cfg
        return self._ncbi_reference(_Stub())

    def delete_reference(self):
        store = Path(os.path.expanduser(self.cfg["reference_store"]))
        found = reference_manager.scan_store(store)
        if not found:
            ui.info(f"no prepared references in {store}")
            return
        sizes = [sum(f.stat().st_size for f in r["dir"].rglob("*") if f.is_file() and not f.is_symlink()) / 1e9
                 for r in found]
        i = ui.choose("Which reference should be deleted?",
                      [f"{r['label']}  ({s:.1f} GB)  {r['dir']}" for r, s in zip(found, sizes)] + ["Cancel"])
        if i >= len(found):
            return
        target = found[i]["dir"]
        users = reference_manager.projects_using(target, Project.list_projects(self.projects_dir))
        if users:
            ui.error(f"not deleted: {target.name} is used by {', '.join(users)}. Choose another reference for these "
                     "projects first (their results need it to be checked or continued)")
            return
        ui.warn(f"this permanently deletes {target} ({sizes[i]:.1f} GB). No project in {self.projects_dir} uses it; "
                "projects in other folders would have to download it again.")
        if ui.ask(f"Type the folder name '{target.name}' to confirm", allow_empty=True, default="") != target.name:
            ui.info("cancelled")
            return
        shutil.rmtree(target)
        ui.ok(f"removed {target}")

    # ------------------------------------------------------------------ 6. reports
    def view_reports(self):
        rows = []
        for d in Project.list_projects(self.projects_dir):
            r = d / "reports" / "final_pipeline_report.html"
            rows.append((d.name, str(r) if r.exists() else "(no final report yet)"))
        ui.table(rows, ["Project", "Report"], max_col=90)
        have = [r for r in rows if r[1].endswith(".html")]
        if have and ui.ask_yes_no("Open a report in the browser?", False):
            self.open_file(have[ui.choose("Report", [r[0] for r in have])][1])

    # ------------------------------------------------------------------ 7. configuration
    def configuration(self):
        ui.header("SETTINGS")
        c = ui.choose(None, ["View default configuration", "Edit a project's configuration", "Return"])
        if c == 0:
            print(C.DEFAULT_CONFIG.read_text())
        elif c == 1:
            p = self.open_project(self.pick_project())
            try:
                cfg, common = p.config(), list(COMMON_SETTINGS)
                while True:
                    ui.section("COMMON SETTINGS")
                    ui.table([(i, k, json.dumps(C.get(cfg, k)), COMMON_SETTINGS[k]) for i, k in enumerate(common, 1)],
                             ["#", "Setting", "Now", "Meaning"], max_col=60)
                    print(ui.fill("Every other setting can be changed by its full name, for example "
                                  "fastp_parameters.length_required; 1 (View default configuration) explains them."))
                    key = ui.ask("Setting to change (number or name; blank to finish)", allow_empty=True, default="")
                    if not key:
                        break
                    if key.isdigit() and 1 <= int(key) <= len(common):
                        key = common[int(key) - 1]
                    if C.get(cfg, key) is None and key.split(".")[0] not in cfg:
                        ui.error(f"unknown setting {key}")
                        continue
                    import yaml
                    raw = ui.ask(f"{key} (current {C.get(cfg, key)!r})")
                    trial = C.deep_merge(cfg, {})
                    C.set_value(trial, key, yaml.safe_load(raw))
                    errs = C.validate(trial, os.cpu_count())
                    if errs:
                        for e in errs:
                            ui.error(e)
                        continue
                    if dashboard.affected(self.context(p), dashboard.of_setting(key)):
                        dashboard.show_affected(self.context(p), dashboard.of_setting(key))
                        if not ui.ask_yes_no(f"Change {key}?", True):
                            ui.info("nothing was changed")
                            continue
                    cfg = trial
                    p.save_config(cfg)
                    ui.ok(f"{key} updated")
            finally:
                p.unlock()


def parse_args(argv):
    ap = argparse.ArgumentParser(prog="rnaseq_pipeline", description="Interactive bulk RNA-seq pipeline (v1)")
    ap.add_argument("--dry-run", action="store_true", help="check tools/paths/inputs/disk and show commands only")
    ap.add_argument("--project", help="open this project directly")
    ap.add_argument("--projects-dir", help=f"where projects are listed/created (default {DEFAULT_PROJECTS_DIR})")
    ap.add_argument("--config", help="YAML file whose values override the default configuration for new projects")
    ap.add_argument("--auto", action="store_true", help="skip stage screens for inexpensive stages "
                                                        "(decisions and expensive steps still ask)")
    ap.add_argument("--check", action="store_true",
                    help="health check: system, configuration, tools (functional test), R/DESeq2, network; exit")
    ap.add_argument("--setup", action="store_true",
                    help="install the scientific programs for this user, or check and repair them (asks first; "
                         "--yes: do not ask; --dry-run: show only)")
    ap.add_argument("--extras", choices=["all", "none"],
                    help="with --setup: also install the GO/Reactome packages and gene annotation of all organisms")
    ap.add_argument("--repair", action="store_true", help="with --setup: make a new installation in any case")
    ap.add_argument("--offline", action="store_true", help="with --setup: use only packages downloaded before")
    ap.add_argument("--remove-setup", action="store_true",
                    help="remove the programs --setup installed (projects and references are kept)")
    ap.add_argument("--yes", action="store_true", help="accept without asking (with --setup, --remove-setup or --relink)")
    ap.add_argument("--quick", action="store_true", help="with --check: skip the functional and network tests")
    ap.add_argument("--validate-project", metavar="DIR",
                    help="re-verify a project (checkpoints, outputs, report, manifest) and print PROJECT HEALTH")
    ap.add_argument("--relink", nargs=2, metavar=("OLD", "NEW"),
                    help="with --project: files outside the project were moved from folder OLD to NEW; compares them "
                         "with their recorded checksums, then records the new place (asks first; --yes to accept)")
    ap.add_argument("--export", metavar="FILE.zip",
                    help="with --project: write a bundle for sharing or archiving (shows the size and asks first)")
    ap.add_argument("--export-kind", choices=["results", "project"], default="results",
                    help="results: report, tables, plots, methods without folder names of this computer (default); "
                         "project: the whole project folder")
    ap.add_argument("--include", action="append", choices=["reads", "reference"],
                    help="with --export-kind project: also add the linked reads or the reference files")
    ap.add_argument("--verify-export", metavar="FILE", help="check a bundle, or the folder it was unpacked into")
    ap.add_argument("--migrate", choices=["preview", "apply", "undo"],
                    help="with --project: update the project file of an older version (a copy is kept)")
    ap.add_argument("--sensitivity", nargs="?", const="declared", choices=["declared", "fixed"],
                    help="with --project: repeat the finished DESeq2 test without each biological sample in turn "
                         "(optional; primary results are not changed). declared: apply the low-count filter to the "
                         "remaining samples (default); fixed: keep the number of samples it asks for")
    ap.add_argument("--runtime-env", choices=["tools", "r"],
                    help="print the path of the bundled conda environment file (for installing the tools)")
    hg = ap.add_argument_group("headless (non-interactive) interface, see docs/HEADLESS_CONTRACT.md")
    hg.add_argument("--headless-run", metavar="DIR", help="run the remaining steps of a project without prompts; "
                    "decisions come from the decisions file (exit 75 = a decision is needed)")
    hg.add_argument("--decisions", metavar="FILE", help="decisions file (default DIR/headless/decisions.json)")
    hg.add_argument("--events", metavar="FILE", help="event log, JSON lines (default DIR/headless/events.jsonl)")
    hg.add_argument("--create-project", metavar="SPEC", help="create a project from a JSON spec; prints JSON")
    hg.add_argument("--validate-fastq", nargs="+", metavar="FILE",
                    help="validate one FASTQ file or a pair (R1 R2) with the pipeline's validator; prints JSON")
    hg.add_argument("--describe", action="store_true",
                    help="print the headless contract (steps, decision keys, exit codes, references) as JSON")
    ap.add_argument("--verbose", "-v", action="store_true", help="show debug output and commands")
    ap.add_argument("--version", action="version", version=f"Pipeline Version: {__version__}")
    return ap.parse_args(argv)


def _project_folder(path, projects_dir):
    """The project folder a user named on the command line, or a clear error listing the projects that exist."""
    p = Path(os.path.expanduser(str(path))).resolve()
    if p.is_dir() and (p / "project.json").exists():
        return p
    root = Path(os.path.expanduser(str(projects_dir)))
    known = sorted(d.name for d in root.glob("*") if (d / "project.json").exists()) if root.is_dir() else []
    problem = f"project folder not found: {p}" if not p.is_dir() else \
        f"{p} is not a pipeline project (it has no project.json)"
    raise PipelineError(problem,
                        cause="the path is mistyped, or the project was created under another name or folder",
                        remedy=(f"projects in {root}: {', '.join(known)}" if known else f"no projects in {root}")
                        + "; to search everywhere: find ~ /media -maxdepth 5 -name project.json 2>/dev/null")


def main(argv=None):
    args = parse_args(argv if argv is not None else sys.argv[1:])
    ui.VERBOSE = args.verbose or bool(C.load().get("verbose"))
    logger.init_base_logging(args.verbose)
    install_signal_handlers()
    ui.prepare_streams()
    runner.DRY_RUN = args.dry_run
    try:
        app = App(args)
        if args.setup or args.remove_setup:
            from . import setup_runtime
            if args.remove_setup:
                return setup_runtime.remove(app, args.yes, args.dry_run)
            return setup_runtime.run(args.dry_run, args.yes, app, extras={"all": True, "none": False}.get(args.extras),
                                     offline=args.offline, repair=args.repair)
        if args.extras or args.offline or args.repair:
            raise PipelineError("--extras, --offline and --repair only apply to --setup")
        if args.yes and not (args.relink or args.export):
            raise PipelineError("--yes only applies to --setup, --remove-setup, --relink and --export")
    except PipelineError as e:
        ui.explain_failure(e)
        return 1
    except (KeyboardInterrupt, UserAbort) as e:
        option = "--remove-setup" if args.remove_setup else "--setup"
        print(f"\n[INFO] stopped{f' by {e.signame}' if isinstance(e, Terminated) else ''}. An unfinished installation "
              "is never used, and one that worked before stays in use.\n"
              f"       Start it again with: rnaseq-pipeline {option}")
        return 143 if isinstance(e, Terminated) else 130
    try:
        if args.runtime_env:
            path, changes = environment_manager.env_file(args.runtime_env)
            if changes:  # on stderr, so that "$(rnaseq-pipeline --runtime-env tools)" still captures only the path
                print(f"note: this CPU lacks AVX2/BMI2; using a compatible environment file ({'; '.join(changes)})",
                      file=sys.stderr)
            print(path)
            return 0
        if args.describe:
            print(json.dumps(headless.describe(), indent=2))
            return 0
        if args.validate_fastq:
            from . import fastq_validator
            if len(args.validate_fastq) > 2:
                print(json.dumps({"contract_version": headless.CONTRACT_VERSION,
                                  "error": {"problem": "give one file, or a pair R1 R2"}}))
                return headless.EXIT_USAGE
            fv = app.cfg["fastq_validation"]
            r1, r2 = args.validate_fastq[0], (args.validate_fastq[1] if len(args.validate_fastq) == 2 else None)
            rows = fastq_validator.validate_sample("upload", r1, r2, fv["allowed_bases"], fv["quality_offset"])
            print(json.dumps({"contract_version": headless.CONTRACT_VERSION, "rows": rows}, default=str))
            return 0 if all(r["status"] != "FAILED" for r in rows) else headless.EXIT_FAILED
        if args.create_project:
            try:
                spec = json.loads(Path(args.create_project).read_text(encoding="utf-8"))
                with contextlib.redirect_stdout(sys.stderr):   # stdout carries only the JSON result
                    out = headless.create_project(spec, app.projects_dir, app.cfg)
            except (OSError, ValueError, headless.ContractError, PipelineError) as e:
                print(json.dumps({"contract_version": headless.CONTRACT_VERSION,
                                  "error": {"problem": str(e), "remedy": getattr(e, "remedy", None)}}))
                return headless.EXIT_USAGE
            print(json.dumps(out, indent=2))
            return 0
        if args.headless_run:
            folder = _project_folder(args.headless_run, app.projects_dir)
            try:
                return app.headless_run(folder, args.decisions, args.events)
            except (headless.ContractError, ValueError) as e:
                print(json.dumps({"contract_version": headless.CONTRACT_VERSION,
                                  "error": {"problem": f"decisions file: {e}"}}))
                return headless.EXIT_USAGE
        if args.check:
            rep = doctor.run(app.cfg, app.envs, app.projects_dir, app.config_sources, quick=args.quick)
            doctor.show(rep)
            return 1 if rep.overall == doctor.FAIL else 0
        if args.validate_project:
            folder = _project_folder(args.validate_project, app.projects_dir)
            overall, rows, pending = project_health.check(folder)
            project_health.show(folder, overall, rows, pending)
            return 1 if overall == project_health.FAIL else 0
        if args.verify_export:
            bad = export.verify(args.verify_export)
            for x in bad[:20]:
                ui.error(x)
            if not bad:
                ui.ok(f"every file is as it was exported: {args.verify_export}")
            return 1 if bad else 0
        if args.migrate or args.export:
            if not args.project:
                raise PipelineError("this option needs --project DIR")
            p = Project.open(_project_folder(args.project, app.projects_dir))
            if args.export:
                return app.export(p, args.export, args.export_kind, args.include or (), yes=args.yes)
            return app.migrate(p, args.migrate)
        if args.sensitivity:
            from . import sensitivity
            if not args.project:
                raise PipelineError("--sensitivity needs --project DIR")
            p = app.open_project(_project_folder(args.project, app.projects_dir))
            try:
                sensitivity.run(app.context(p), args.sensitivity)
            finally:
                p.unlock()
            return 0
        if args.relink:
            if not args.project:
                raise PipelineError("--relink needs --project DIR")
            p = Project.open(_project_folder(args.project, app.projects_dir))
            return 0 if app.relink(p, *args.relink, yes=args.yes) else 1
        if args.project:
            args.project = str(_project_folder(args.project, app.projects_dir))
            if args.dry_run:
                p = Project.open(args.project)
                logger.attach_project(p.path("logs"))
                app.dry_run(p)
                return 0
            app.resume_project(Path(args.project))
            return 1 if app.failed else 0
        if args.dry_run:
            ui.info("DRY-RUN mode: no tool will be executed and no data downloaded")
        return app.main_menu()
    except UserAbort:
        print()
        return 0
    except Terminated as e:
        print(f"\n[INFO] stopped by {e.signame}; the project can be resumed")
        return 143
    except KeyboardInterrupt:
        print("\n[INFO] interrupted by user")
        return 130
    except PipelineError as e:
        ui.explain_failure(e)
        return 1
    except OSError as e:
        ui.explain_failure(file_problem(e))
        return 1
