"""Makes docs/verification_results.md and .json from the matrix and the outcome of real test runs.
    python tests/verification_table.py OUT_FOLDER ENVIRONMENT_TEXT RESULT.xml [RESULT.xml ...]      (pytest --junitxml)
A cell passes only if every test named for it was run and passed; otherwise it says FAIL, NOT RUN or BLOCKED (skipped)."""
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import yaml

out, environment, files = Path(sys.argv[1]), sys.argv[2], sys.argv[3:]
matrix = yaml.safe_load((Path(__file__).parent / "verification_matrix.yaml").read_text(encoding="utf-8"))
ran = {}
for f in files:
    for c in ET.parse(f).iter("testcase"):
        kind = {x.tag for x in c}
        state = "FAIL" if kind & {"failure", "error"} else "BLOCKED" if "skipped" in kind else "PASS"
        key = f"{'/'.join(c.get('classname').split('.')[-2:])}.py::{c.get('name')}"
        if key in ran and ran[key][0] != state:
            state = "FAIL"
        ran[key] = (state, float(c.get("time") or 0))


def outcome(name):
    hits = {k: v for k, v in ran.items() if k == name or k.startswith((name + "[", name + "::"))}
    states = {v[0] for v in hits.values()}
    state = next((s for s in ("FAIL", "BLOCKED") if s in states), "PASS" if hits else "NOT RUN")
    return state, len(hits), round(sum(v[1] for v in hits.values()), 1)


rows, md = [], []
for step, own in matrix["steps"].items():
    for case, expected in matrix["cases"].items():
        value = own.get(case, matrix["common"].get(case))
        row = {"id": f"{list(matrix['steps']).index(step) + 1:02d}-{case}", "step": step, "case": case, "expected": expected}
        if isinstance(value, dict):
            row |= {"result": "NOT APPLICABLE", "reason": value["none"]}
        else:
            each = {t: outcome(t) for t in value}
            states = [x[0] for x in each.values()]
            row |= {"result": next((s for s in ("FAIL", "NOT RUN", "BLOCKED") if s in states), "PASS"),
                    "tests": value, "test_cases": sum(x[1] for x in each.values()), "seconds": round(sum(x[2] for x in each.values()), 1)}
        rows.append(row)
total = {s: sum(v[0] == s for v in ran.values()) for s in ("PASS", "FAIL", "BLOCKED")}
json.dump({"environment": environment, "tests_run": total, "cells": rows}, open(out / "verification_results.json", "w"), indent=1)
short = {"PASS": "pass", "NOT APPLICABLE": "–"}
md = ["# Verification results", "", f"Environment: {environment}", "",
      f"Tests run: {sum(total.values())} ({total['PASS']} passed, {total['FAIL']} failed, {total['BLOCKED']} skipped). The reads are "
      "simulated with known truth; programs are the real ones unless a test simulates a failure of one.", "",
      "Written by `tests/verification_table.py`; the tests behind each cell are in `tests/verification_matrix.yaml`, "
      "the details (test IDs, durations) in `verification_results.json`.", "",
      "| Step | " + " | ".join(c.replace("_", " ") for c in matrix["cases"]) + " |", "|---" * (len(matrix["cases"]) + 1) + "|"]
for step in matrix["steps"]:
    md.append(f"| {step} | " + " | ".join(short.get(r["result"], f"**{r['result']}**") for r in rows if r["step"] == step) + " |")
md += ["", "What each column means:", ""] + [f"* **{c.replace('_', ' ')}**: {t}" for c, t in matrix["cases"].items()]
md += ["", "Not applicable (–):", ""] + [f"* {r['step']}, {r['case'].replace('_', ' ')}: {r['reason']}" for r in rows if "reason" in r]
(out / "verification_results.md").write_text("\n".join(md) + "\n", encoding="utf-8", newline="\n")
bad = [r["id"] for r in rows if r["result"] in ("FAIL", "NOT RUN", "BLOCKED")]
print(total, "cells not proven:", bad or "none")
sys.exit(bool(bad or total["FAIL"]))
