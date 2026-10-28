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

from . import doctor, headless, project_health
from . import (PipelineError, Terminated, install_signal_handlers, UserAbort, __version__, alignment, data_manager, dependency_manager, entrez, environment_manager, logger, reference_manager, runner, storage, system_check, ui, workflow)
from . import config as C
from . import validators as V
from .project import DEFAULT_PROJECTS_DIR, Project

BANNER = f"""
===========================================================
        BULK RNA-seq ANALYSIS PIPELINE
                 Version {__version__}
===========================================================

Language architecture:
Python -> preprocessing / QC / alignment / quantification
R      -> DESeq2 / differential expression / downstream analysis
"""


class App:
    def __init__(self, args):
        self.args = args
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
        session = headless.Session(p.root, decisions, events)   # ContractError for a bad decisions file
        try:
            p.lock()
        except PipelineError as e:
            session.close()
            raise e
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
        print(BANNER)
        while True:
            try:
                c = ui.choose("MAIN MENU", ["Start New RNA-seq Project", "Resume Existing Project",
                                            "Validate Existing Project", "Manage Dependencies / Environment",
                                            "Manage Reference Databases", "View Previous Reports",
                                            "Pipeline Configuration", "Exit"])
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
            finally:
                logger.detach_project()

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
                                 "(tools can be installed later from main menu 4)", default=True):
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
        logger.attach_project(p.path("logs"))
        (p.path("pipeline_manifest", "system_information.txt")).write_text(
            "\n".join(f"{k}: {v}" for k, v in linfo.items()) + "\n")
        ctx = self.context(p)
        ctx.cp.write("project_initialized", [p.path("pipeline_manifest", "system_information.txt")],
                     params={"name": name})
        ui.ok(f"project created: {p.root}")
        try:
            self.choose_data(p)
            self.select_reference(p)
        except UserAbort:
            p.unlock()
            ui.info(f"project '{p.name}' was saved without complete inputs. Open it again with "
                    "'Resume Existing Project' and you will be asked for the missing data/reference.")
            raise
        self.optional_databases(p)
        self.select_samples(p)
        if ui.ask_yes_no("Start the pipeline now?", default=True):
            workflow.run_pipeline(self.context(p))
        p.unlock()

    # ------------------------------------------------------------------ data input
    def choose_data(self, p):
        while True:
            c = ui.choose("DATA INPUT", ["Search NCBI for a dataset (keywords / fields, no accession needed)",
                                         "NCBI SRA accession(s)", "NCBI GEO accession", "ENA accession(s)",
                                         "Local FASTQ files", "Existing project data"])
            try:
                if c == 0:
                    self._entrez_search(p)
                elif c in (1, 2, 3):
                    self._public(p, {1: "sra", 2: "geo", 3: "ena"}[c])
                elif c == 4:
                    self._local(p)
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

    def _confirm_local(self, p, samples, mode, source):
        ui.section("DETECTED SAMPLES")
        ui.table([(s["id"], s["bio_unit"], s["r1"].name, s["r2"].name if s["r2"] else "-") for s in samples],
                 ["Sample", "Biological unit", "R1", "R2"])
        layout = "paired-end" if samples[0]["r2"] else "single-end"
        ui.info(f"{len(samples)} sample(s), {layout}")
        if not ui.ask_yes_no("Is this sample list and read type correct?", default=True):
            if ui.ask_yes_no("Rename samples?", default=False):
                for s in samples:
                    s["id"] = ui.ask(f"  name for {s['r1'].name}", default=s["id"], validator=V.sample_name)
                if len({s['id'] for s in samples}) != len(samples):
                    raise ValueError("sample names must be unique")
            else:
                raise ValueError("sample detection rejected; rename files as <sample>_R1/_R2.fastq.gz and retry")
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
            workflow.show_status(ctx)
            c = ui.choose(f"PROJECT: {p.name}", [
                "Continue pipeline (run remaining stages)", "Re-run a specific stage", "Select samples (all / subset)",
                "Samples: status / re-include failed", "Choose or replace the data source",
                "Change reference", "Experimental design (edit / confirm)", "Clean up intermediate files",
                "Dry run (show what would be executed)", "Return to main menu"])
            if c == 0:
                self.ensure_inputs(p)
                workflow.run_pipeline(self.context(p))
            elif c == 1:
                i = ui.choose("Stage", [s.title for s in workflow.STAGES])
                st = workflow.STAGES[i]
                if ctx.cp.exists(st.key) and ui.ask_yes_no(
                        f"Mark '{st.title}' for re-run? (outputs are kept; downstream stages will re-run)", True):
                    ctx.cp.invalidate(st.key, "re-run requested by user")
                workflow.run_pipeline(self.context(p), from_stage=st.key)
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
                self.select_reference(p)
            elif c == 6:
                if ctx.cp.exists("design_confirmed"):
                    ctx.cp.invalidate("design_confirmed", "design edited by user")
                workflow.run_pipeline(self.context(p), from_stage="design_confirmed", only="design_confirmed")
            elif c == 7:
                self.cleanup(ctx)
            elif c == 8:
                self.dry_run(p)
            else:
                return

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
        for key in done:
            cp.invalidate(key, "data source replaced")
        n = len(p.samples)
        for k in ("samples", "accessions"):
            p.state[k] = {} if k == "samples" else []
        for k in ("data_source", "read_type", "organism_hint", "selected_samples", "qc_decision",
                  "strandedness", "design", "design_draft", "count_units", "count_unit_runs"):
            p.state[k] = None
        p.save()
        p.log_event(f"data source replaced ({n} sample record(s) removed; files kept)")
        ui.ok(f"removed {n} sample record(s); downloaded files were kept on disk")
        self.choose_data(p)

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
        p = self.open_project(self.pick_project())
        try:
            ctx = self.context(p)
            ui.info("deep validation: re-hashing all recorded outputs and re-running stage integrity checks")
            overall, rows, pending = project_health.check(p.root)
            project_health.show(p.root, overall, rows, pending)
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
        ui.header("DEPENDENCIES / ENVIRONMENT")
        ui.kv([("Conda/mamba", self.envs.conda_bin() or "not found"),
               ("Tools env", self.envs.prefix("tools") or f"{self.envs.names['tools']} (not created)"),
               ("R env", self.envs.prefix("r") or f"{self.envs.names['r']} (not created)")])
        tools = dependency_manager.detect_tools()
        r_info, r_pkgs = dependency_manager.detect_r(self.envs.rscript())
        dependency_manager.report(tools, r_info, r_pkgs)
        c = ui.choose("OPTIONS", ["Install missing components (asks before running anything)",
                                  "Install optional annotation packages (GO/Reactome, OrgDb)",
                                  "Export environment records (environment.yml, versions, system info)",
                                  "Return"])
        log = Path.home() / ".rnaseq_pipeline" / "install.log"
        if c == 0:
            if dependency_manager.interactive_install(self.envs, tools, r_info, r_pkgs, log):
                self.envs = environment_manager.Environments(self.cfg)
                self.envs.activate()
                self.check_dependencies()
        elif c == 1:
            cat = C.load_catalog()
            orgdbs = {k: v["bioc_orgdb"] for k, v in cat["organisms"].items()}
            i = ui.choose("Organism", list(orgdbs))
            pkgs = ["bioconductor-clusterprofiler", "bioconductor-" + orgdbs[list(orgdbs)[i]].lower(),
                    "bioconductor-reactomepa"]
            cmd = self.envs.install_commands("r", pkgs)
            print("Command that would be executed:\n  " + runner.fmt(cmd))
            if ui.ask_yes_no("Proceed? (~0.5 GB)", False):
                self.envs.run_install(cmd, log)
        elif c == 2:
            out = Path.home() / ".rnaseq_pipeline" / "environment_export"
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
        ui.warn(f"this permanently deletes {target} ({sizes[i]:.1f} GB). Projects using it will re-download.")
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
            i = ui.choose("Report", [r[0] for r in have])
            opener = shutil.which("wslview") or shutil.which("xdg-open")
            if opener:
                subprocess.Popen([opener, have[i][1]], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            else:
                ui.info(f"open this file in a browser: {have[i][1]}")

    # ------------------------------------------------------------------ 7. configuration
    def configuration(self):
        ui.header("PIPELINE CONFIGURATION")
        c = ui.choose(None, ["View default configuration", "Edit a project's configuration", "Return"])
        if c == 0:
            print(C.DEFAULT_CONFIG.read_text())
        elif c == 1:
            p = self.open_project(self.pick_project())
            try:
                cfg = p.config()
                while True:
                    key = ui.ask("Setting to change (dotted key, e.g. alpha or fastp_parameters.length_required; "
                                 "blank to finish)", allow_empty=True, default="")
                    if not key:
                        break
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
    ap.add_argument("--quick", action="store_true", help="with --check: skip the functional and network tests")
    ap.add_argument("--validate-project", metavar="DIR",
                    help="re-verify a project (checkpoints, outputs, report, manifest) and print PROJECT HEALTH")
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
    runner.DRY_RUN = args.dry_run
    try:
        app = App(args)
    except PipelineError as e:
        ui.explain_failure(e)
        return 1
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
        if args.project:
            args.project = str(_project_folder(args.project, app.projects_dir))
            if args.dry_run:
                p = Project.open(args.project)
                logger.attach_project(p.path("logs"))
                app.dry_run(p)
                return 0
            app.resume_project(Path(args.project))
            return 0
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
