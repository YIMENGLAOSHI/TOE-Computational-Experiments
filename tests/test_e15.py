"""E15: the four frozen claims, the coverage rule, and the discriminant's two sides."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E15"))

import run_e15 as E  # noqa: E402

LEDGER = ROOT / "evidence" / "ledgers" / "E15_summary.json"


@pytest.fixture(scope="module")
def res():
    return E.run()


def test_every_claim_passes(res):
    assert res["state"] == "PASS"
    assert all(v["pass"] for v in res["verdict"].values()), res["verdict"]


def test_controls_are_green(res):
    assert res["controls_ok"], [c for c in res["controls"] if not c["ok"]]


def test_sum_rule_is_separable_from_min_and_max(res):
    p = res["pred"]["slow"]
    assert p["sum_over_min"] >= E.SUM_VS_MIN
    assert abs(p["b_M1"] - p["b_min"]) / p["b_M1"] > 0.5
    assert abs(p["b_M1"] - p["b_max"]) / p["b_M1"] > 0.40   # 45.6%, measured


def test_h1_observed_sits_on_the_sum_rule(res):
    v = res["verdict"]["H1"]
    assert v["err_sum"] <= E.REL_TAIL
    assert v["err_min"] > 1.0            # the min rule is off by more than 100%


def test_h2_reads_the_slaved_parent_not_its_own_coefficient(res):
    v = res["verdict"]["H2"]
    assert v["err_slave"] <= E.REL_TAIL
    assert v["err_own"] >= E.FAR


def test_loop_breaks_the_forward_sweep(res):
    assert res["verdict"]["H3"]["worst_sweep_gap"] >= E.SWEEP_TEETH


def test_loop_collapses_the_tail_to_one_root(res):
    v = res["verdict"]["H4"]
    assert v["spread"] <= E.SPREAD_LOCAL
    assert v["null_spread"] >= E.SPREAD_NULL
    assert max(v["err_root"]) <= E.REL_TAIL


def test_coverage_rule_was_met_in_every_cell(res):
    for cid, c in res["cells"].items():
        assert c["coverage_ok"], (cid, c["coverage_worst"])
        assert c["coverage_worst"] <= E.COVER


def test_predictions_do_not_touch_the_model():
    """predict() must be analytic: it is the only thing frozen in the PREREG."""
    p = E.predict()
    assert p["slow"]["b_M1"] > p["slow"]["b_min"]
    assert p["loop"]["root"] > 0.0
    assert max(p["loop"]["dev_sweep"].values()) >= E.SWEEP_TEETH


def test_run_is_deterministic():
    a = E.run()
    b = E.run()
    assert json.dumps(a["verdict"], sort_keys=True) == json.dumps(b["verdict"], sort_keys=True)


def test_ledger_matches_a_fresh_run(res):
    if not LEDGER.exists():
        pytest.skip("no ledger yet")
    led = json.loads(LEDGER.read_text("utf-8"))
    assert led["state"] == res["state"]
    assert led["controls_ok"] == res["controls_ok"]
    for k, v in res["verdict"].items():
        assert led["verdict"][k]["pass"] == v["pass"]
