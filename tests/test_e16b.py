"""E16/E16b: the discriminant stays a pure function, and the ledgers stay honest."""
from __future__ import annotations
import hashlib, json
from pathlib import Path

from experiments.E16.discriminant import dominance, merge_rule, cycle_from_readings, rel

ROOT = Path(__file__).resolve().parents[1]
LED = ROOT / "evidence" / "ledgers"


def test_discriminant_is_pure_and_parameter_free():
    # own coefficient: reading close to b_own
    assert dominance(1.0, 0.2, 1.02) == "own"
    # slaved: reading close to the slowest upstream
    assert dominance(5.0, 0.2, 0.21) == "slaved"
    # two candidates closer than the margin cannot be told apart - that is the point of the margin
    assert dominance(1.00, 0.99, 1.0) == "ambiguous"


def test_merge_rule_refuses_to_pick_when_the_two_rules_coincide():
    # additive and selective-min agree to 3%: below the 5% margin, so the rule is undecidable
    assert merge_rule(0.50, 0.485, 0.70, 0.50) == "undecidable"
    # they differ by 2x: additive is the only one that matches the reading
    assert merge_rule(0.58, 0.29, 0.32, 0.5836) == "additive"


def test_cycle_detector_needs_three_nodes_and_a_b_spread():
    assert cycle_from_readings([(1, 2.4, 1.20), (2, 1.25, 1.19), (3, 2.42, 1.192)])
    # readings do not collapse
    assert not cycle_from_readings([(1, 2.4, 1.20), (2, 1.25, 0.60), (3, 2.42, 0.30)])
    # only two nodes
    assert not cycle_from_readings([(1, 2.4, 1.20), (2, 1.25, 1.19)])


def test_rel_always_divides_by_the_reference():
    assert abs(rel(1.1, 1.0) - 0.1) < 1e-12
    assert abs(rel(1.0, 2.0) - 0.5) < 1e-12


def test_e16_prereg_is_frozen_and_the_ledger_says_fail():
    pre = ROOT / "experiments" / "E16" / "PREREGISTRATION.md"
    raw = LED / "E16_raw.json"
    assert pre.is_file() and raw.is_file()
    led = json.loads(raw.read_text(encoding="utf-8"))
    assert len(led["records"]) == 74
    for tag in ("DAG-00", "DEGEN-00", "LOOP1-00", "LOOP2-00"):
        assert any(r["tag"] == tag for r in led["records"])
    summ = json.loads((LED / "E16_summary.json").read_text(encoding="utf-8"))
    assert summ["state"] in ("PASS", "FAIL")
    # the ledger must not be silently rewritten into a pass
    assert summ["state"] == "FAIL"


def test_e16b_prereg_sha_matches_the_frozen_file():
    pre = ROOT / "experiments" / "E16b" / "PREREGISTRATION.md"
    sha = hashlib.sha256(pre.read_bytes()).hexdigest()
    summ = json.loads((LED / "E16b_summary.json").read_text(encoding="utf-8"))
    assert summ["protocol"] == "E16b"
    assert summ["prereg_sha256"] == sha
    assert set(summ["claims"]) == {"F1", "F2", "F3", "F4", "F5", "F6"}


def test_e16b_reports_both_the_passes_and_the_failures():
    summ = json.loads((LED / "E16b_summary.json").read_text(encoding="utf-8"))
    c = summ["claims"]
    # what held
    assert c["F1"]["pass"] and c["F2"]["pass"] and c["F4"]["pass"]
    # what did not - recorded, not hidden
    assert not c["F3"]["pass"] and not c["F5"]["pass"] and not c["F6"]["pass"]
    assert summ["state"] == "FAIL"
    # the loop-collapse negative is the sharp one: heterogeneous cycles do not collapse
    assert c["F3"]["LOOP2"] == 0.0
    # the detector's false-positive rate is the other sharp one
    assert c["F5"]["dag_false_positive"] > 0.5
