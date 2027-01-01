"""tests/verification_matrix.yaml: complete for the real steps, and every test it names exists."""
import ast
import re

import yaml

from conftest import ROOT
from rnaseq_pipeline import workflow

MATRIX = yaml.safe_load((ROOT / "tests" / "verification_matrix.yaml").read_text(encoding="utf-8"))


def cells():
    for step, own in MATRIX["steps"].items():
        for case in MATRIX["cases"]:
            yield step, case, own.get(case, MATRIX["common"].get(case))


def test_every_step_and_case_has_an_answer():
    assert list(MATRIX["steps"]) == [s.key for s in workflow.STAGES]
    for step, case, value in cells():
        assert value, (step, case)
        assert isinstance(value, list) or value["none"], (step, case)
    assert all(set(own) <= set(MATRIX["cases"]) for own in MATRIX["steps"].values())


def test_named_tests_exist():
    functions = {}
    for f in (ROOT / "tests").glob("*/test_*.py"):
        functions[f"{f.parent.name}/{f.name}"] = {n.name for n in ast.walk(ast.parse(f.read_text(encoding="utf-8")))
                                                  if isinstance(n, ast.FunctionDef)}
    for step, case, value in cells():
        for t in value if isinstance(value, list) else ():
            file, _, name = t.partition("::")
            assert file in functions, (step, case, t)
            assert not name or re.sub(r"\[.*", "", name, flags=re.S) in functions[file], (step, case, t)
