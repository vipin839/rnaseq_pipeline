"""Leave-one-out: which refits are allowed, and honest counting."""
import pytest

from rnaseq_pipeline import sensitivity as se


def table(**cols):
    """table(condition='CCTT', pair='1212')"""
    n = len(next(iter(cols.values())))
    return {"columns": list(cols), "rows": {f"s{i}": {c: ("x" if c != "condition" else "") + v[i] for c, v in cols.items()}
                                            for i in range(n)}}


D = {"variables": ["condition"], "formula": "~ condition", "reference_level": "C", "contrasts": [["T", "C"]]}
P = {"min_count_filter": {"min_samples": "smallest_group"}}


def test_two_against_two_supports_nothing():
    refits, skipped = se.plan(table(condition="CCTT"), D, "declared", P, 2)
    assert refits == [] and len(skipped) == 4 and all("without biological replicates" in x["reason"] for x in skipped)


def test_only_the_larger_group_can_lose_a_sample():
    refits, skipped = se.plan(table(condition="CCCTT"), D, "declared", P, 2)
    assert [r["left_out"] for r in refits] == [["s0"], ["s1"], ["s2"]] and len(skipped) == 2


@pytest.mark.parametrize("rule,need", [("declared", [3, 3, 3, 3, 3, 3, 3, 3]), ("fixed", [4] * 8)])
def test_filter_rules(rule, need):
    refits, _ = se.plan(table(condition="CCCCTTTT"), D, rule, P, 4)
    assert [r["min_samples"] for r in refits] == need


def test_number_chosen_by_the_user_stays():
    refits, _ = se.plan(table(condition="CCCTTT"), D, "declared", {"min_count_filter": {"min_samples": 5}}, 5)
    assert {r["min_samples"] for r in refits} == {5}


def test_pairs_are_left_out_together():
    d = {**D, "variables": ["pair", "condition"], "formula": "~ pair + condition"}
    refits, skipped = se.plan(table(condition="CTCTCTCT", pair="11223344"), d, "declared", P, 4)
    assert [r["left_out"] for r in refits] == [["s0", "s1"], ["s2", "s3"], ["s4", "s5"], ["s6", "s7"]] and not skipped


def test_a_batch_that_keeps_both_groups_loses_only_one_sample():
    d = {**D, "variables": ["batch", "condition"], "formula": "~ batch + condition"}
    refits, _ = se.plan(table(condition="CCTTCCTT", batch="11112222"), d, "declared", P, 4)
    assert [len(r["left_out"]) for r in refits] == [1] * 8


def test_counts_have_denominators():
    primary = {"keeps": (2.0, 0.001), "loses": (1.1, 0.04), "turns": (1.5, 0.01), "low": (3.0, 0.01), "new": (1.2, 0.06),
               "none": (0.5, None)}
    a = {"keeps": (2.1, .001, .002), "loses": (0.9, .001, .002), "turns": (-0.1, .5, .6), "new": (1.3, .001, .01), "none": (0.4, None, None)}
    b = {"keeps": (1.9, .001, .002), "loses": (1.2, .01, None), "turns": (1.6, .001, .01), "new": (1.1, .05, .08), "none": (0.4, .3, None)}
    r = {x[0]: dict(zip(se.COLUMNS, x)) for x in se.compare(primary, [("A", a), ("B", b)], 0.05, 1.0)}
    assert (r["keeps"]["same_direction"], r["keeps"]["same_call"], r["keeps"]["influential_omissions"]) == ("2/2", "2/2", "")
    assert (r["loses"]["same_direction"], r["loses"]["same_call"], r["loses"]["without_adjusted_p_value"]) == ("2/2", "0/1", 1)
    assert (r["turns"]["same_direction"], r["turns"]["influential_omissions"]) == ("1/2", "A")
    assert (r["low"]["same_direction"], r["low"]["same_call"], r["low"]["not_tested_low_counts"]) == ("unavailable", "unavailable", 2)
    assert r["new"]["primary_call"] == "ns" and r["new"]["influential_omissions"] == "A" and r["new"]["same_call"] == "1/2"
    assert (r["none"]["same_call"], r["none"]["without_p_value"]) == ("unavailable", 1)
    assert (r["keeps"]["log2fc_min"], r["keeps"]["log2fc_max"]) == (1.9, 2.1)


@pytest.mark.parametrize("lfc,padj,expected", [(1.0, 0.0499, "up"), (0.9999, 0.01, "ns"), (-1.0, 0.01, "down"), (2, 0.05, "ns"),
                                               (2, None, "ns")])
def test_limits_are_exact(lfc, padj, expected):
    assert se.call(lfc, padj, 0.05, 1.0) == expected
