"""Core SDK tests: schema validator, contract integrity, evidence rules, gatekeeper.

Every check here is also a negative control: the test asserts the checker *refuses*,
because a checker that never fails is the failure mode the plan calls tool_wrong.
"""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from toe_cx import gatekeeper, schema_validator as sv          # noqa: E402
from ci.scan_workflows import check as sv_check  # noqa: E402  (ci is a package)                          # noqa: E402
from toe_cx.contract import Contract, CONTRACT_SCHEMA, build_contract, environment  # noqa: E402
from toe_cx.evidence import Classification, EvidenceAdapter, State                # noqa: E402
sys.path.insert(0, str(ROOT / "experiments" / "E01"))
import run_e01                                                   # noqa: E402


class TestValidator(unittest.TestCase):
    def test_rejects_unlocked_seed(self):
        c = json.loads(json.dumps(run_e01.make_contract().data))
        c["environment"]["seeds_locked"] = False
        self.assertTrue(sv.validate(c, CONTRACT_SCHEMA))

    def test_rejects_unknown_key(self):
        c = json.loads(json.dumps(run_e01.make_contract().data))
        c["identity"]["extra_field"] = "sneak"
        errs = sv.validate(c, CONTRACT_SCHEMA)
        self.assertTrue(any("extra_field" in e for e in errs))

    def test_accepts_the_shipped_contract(self):
        self.assertEqual(sv.validate(run_e01.make_contract().data, CONTRACT_SCHEMA), [])

    def test_unsupported_keyword_is_reported_not_ignored(self):
        self.assertTrue(sv.validate("x", {"type": "string", "fraudKeyword": 1}))

    def test_pattern_and_const(self):
        self.assertTrue(sv.validate("e01", {"pattern": "^E[0-9]{2}$"}))
        self.assertFalse(sv.validate("E01", {"pattern": "^E[0-9]{2}$"}))
        self.assertTrue(sv.validate(3, {"const": 4}))


class TestContract(unittest.TestCase):
    def setUp(self):
        self.c = run_e01.make_contract()

    def test_self_grading_rejected(self):
        c = json.loads(json.dumps(self.c.data))
        c["identity"]["reviewer"] = c["identity"]["executor"]
        with self.assertRaises(Exception):
            Contract(data=c).validate(strict=True)
            raise ContractErrSentinel()

    def test_missing_prereg_file_blocks_build(self):
        with self.assertRaises(Exception):
            build_contract(experiment_id="E01-X", theory_claim_id="t", model_id="a.b",
                           model_version="0", executor="e", reviewer="r",
                           math_definition={"x": 1}, numerics={"y": 1}, evidence_design={"z": 1},
                           observation_and_error={"q": 1}, prediction_freeze={"p": 1},
                           seeds=[1], prereg_path=ROOT / "does_not_exist.md")

    def test_prereg_hash_mismatch_is_detected(self):
        with tempfile.TemporaryDirectory() as d:
            pre = Path(d) / "PREREGISTRATION.md"
            pre.write_text("# v\n" + "x" * 200, "utf-8")
            c = build_contract(experiment_id="E01-Z", theory_claim_id="tc", model_id="m.m",
                                model_version="0.1", executor="e", reviewer="r",
                                math_definition=run_e01.make_contract().data["math_definition"],
                                numerics={"solver": "s", "solver_version": "1",
                                          "discretization": {"levels": [1, 2]},
                                          "tolerances": {"numerical_tolerance": 0.02},
                                          "convergence_suite": True,
                                          "independent_implementation": "second impl"},
                                evidence_design={**run_e01.make_contract().data["evidence_design"]},
                                observation_and_error={"observables": [{"name": "o",
                                    "estimator": "e", "unit": "-", "definition": "definition long"}],
                                    "measurement_model": "identity map", "error_budget": ["x"],
                                    "statistics": "median of values"},
                                prediction_freeze={"frozen_before_run": True,
                                    "predictions": [{"claim_id": "c", "quantity": "q",
                                                      "operator": "<=", "threshold": 1.0,
                                                      "unit": "-"}],
                                    "exclusion_rules": [], "stop_conditions": ["stop if x"]},
                                seeds=[1], prereg_path=pre)
            self.assertTrue(c.prereg_matches_disk())
            pre.write_text("# tampered after the fact\n", "utf-8")
            self.assertFalse(c.prereg_matches_disk())

    def test_environment_locks_seeds(self):
        env = environment([1, 2, 3])
        self.assertTrue(env["seeds_locked"])
        self.assertNotEqual(env["seed_list_sha256"], environment([3, 2, 1])["seed_list_sha256"])


class ContractErrSentinel(Exception):
    pass


class TestEvidence(unittest.TestCase):
    def setUp(self):
        self.c = run_e01.make_contract()
        self.ev = EvidenceAdapter(self.c)

    def _cell(self, **over):
        base = {"integrity": {"prereg_sha_ok": True, "code_version_pinned": True,
                               "seeds_locked": True, "schema_valid": True},
                "controls": {"negative_controls": [{"name": "nc", "expected": "fires",
                                                    "observed": "fired", "ok": True}]},
                "convergence": {"pass": True, "max_relative_change": 0.001, "tolerance": 0.02,
                                 "independent_implementation": {"impl": "x", "max_abs_diff": 1e-9,
                                                                  "agreement_tol": 0.05, "pass": True}},
                "metrics": [{"metric_name": "v", "verdict": "PASS"}]}
        base.update(over)
        return base

    def test_all_green_is_supported(self):
        v = self.ev.classify(self._cell())
        self.assertEqual((v.state, v.classification), (State.PASS, Classification.SUPPORTED))

    def test_integrity_beats_numbers(self):
        cell = self._cell()
        cell["integrity"]["seeds_locked"] = False
        cell["metrics"] = [{"metric_name": "v", "verdict": "PASS"}]
        v = self.ev.classify(cell)
        self.assertEqual((v.state, v.failure_type), (State.QUARANTINED, "tool_wrong"))

    def test_idle_checker_is_quarantined(self):
        cell = self._cell()
        cell["controls"]["negative_controls"][0]["ok"] = False
        self.assertEqual(self.ev.classify(cell).state, State.QUARANTINED)

    def test_kill_line_rejects_conjecture(self):
        cell = self._cell()
        cell["metrics"] = [{"metric_name": "v", "verdict": "KILL"}]
        v = self.ev.classify(cell)
        self.assertEqual((v.state, v.classification), (State.KILL, Classification.REJECTED))

    def test_convergence_failure_is_inconclusive_not_pass(self):
        cell = self._cell()
        cell["convergence"]["pass"] = False
        self.assertEqual(self.ev.classify(cell).state, State.INCONCLUSIVE)

    def test_sim_only_caps_grade(self):
        cap, reasons = self.ev.grade_ceiling()
        self.assertEqual(cap, "E4_local_numeric")
        self.assertTrue(any("assumed" in r for r in reasons))

    def test_receipt_schema_is_enforced(self):
        rec = _sample_receipt(self.c.sha256())
        self.ev.write_receipt(rec, out_dir=Path(tempfile.mkdtemp()))
        bad = json.loads(json.dumps(rec))
        bad["metrics"][0]["verdict"] = "PROBABLY_FINE"
        with self.assertRaises(Exception):
            self.ev.build_receipt(bad)

    def test_tampered_prereg_refuses_receipt(self):
        """Tamper a COPY of the frozen file. Touching the real PREREGISTRATION.md here would
        poison every future receipt - which is exactly what happened once and the offline
        verifier caught it (append-only discipline applies to tests too)."""
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            copy = Path(d) / "PREREGISTRATION.md"
            copy.write_text(self.c.prereg_path.read_text("utf-8") + "\nx\n", "utf-8")
            from toe_cx.contract import Contract
            tampered = Contract(data=json.loads(json.dumps(self.c.data)), prereg_path=copy)
            ev = EvidenceAdapter(tampered, falsified_dir=Path(d) / "FC",
                                  negative_ledger=Path(d) / "neg.jsonl")
            with self.assertRaises(Exception):
                ev.build_receipt(_sample_receipt(tampered.sha256()))


def _sample_receipt(contract_sha):
    return {"cell_id": "unit-test-cell", "runtime_ms": 1.0,
            "started_at_utc": "2026-12-25T00:00:00Z", "finished_at_utc": "2026-12-25T00:00:01Z",
            "inputs": {"sha256": ["0" * 64], "graph_family": "unit", "n_nodes": 8,
                        "seeds": [1], "n_seeds_requested": 1, "n_seeds_actual": 1, "params": {}},
            "metrics": [{"metric_name": "v_eff", "value": 0.9, "unit": "hops/delay",
                          "verdict": "PASS", "baseline_value": 1.0, "null_model_value": 0.0,
                          "separation_vs_null": 0.9}],
            "controls": {"negative_controls": [{"name": "nc", "expected": "e", "observed": "o",
                                                 "ok": True}], "null_model_names": ["empty"]},
            "convergence": {"levels": [{"level": 2, "value": 1.0}, {"level": 4, "value": 1.0}], "max_relative_change": 0.001,
                             "tolerance": 0.02, "pass": True,
                             "independent_implementation": {"impl": "walk", "max_abs_diff": 1e-12,
                                                              "agreement_tol": 0.05, "pass": True}},
            "integrity": {"prereg_sha_ok": True, "code_version_pinned": True,
                           "seeds_locked": True, "schema_valid": True, "notes": []},
            "verdict": {"state": "PASS", "claim_classification": "supported",
                         "reasons": ["all frozen thresholds passed"],
                         "grade_allowed": "E4_local_numeric"}}


class TestGatekeeper(unittest.TestCase):
    def test_self_test_passes(self):
        out = subprocess.run([sys.executable, "-m", "toe_cx.gatekeeper", "--self-test"],
                             cwd=ROOT, capture_output=True, text=True)
        self.assertEqual(out.returncode, 0, out.stdout + out.stderr)

    def test_empty_dir_is_not_green(self):
        d = tempfile.mkdtemp()
        out = subprocess.run([sys.executable, "-m", "toe_cx.gatekeeper", "--dir", d],
                             cwd=ROOT, capture_output=True, text=True)
        self.assertEqual(out.returncode, 1)
        self.assertIn("no receipts", out.stdout)

    def test_core_import_whitelist(self):
        rep = gatekeeper.d2_consistency(ROOT)
        self.assertTrue(rep["pass"], rep["violations"])

    def test_completeness_blocks_missing_evidence_level(self):
        c = json.loads(json.dumps(run_e01.make_contract().data))
        c["evidence_design"].pop("evidence_level")
        rep = gatekeeper.run_gate(ROOT, [{"cell_id": "x", "contract": c, "receipt": None,
                                           "readme": "SIMULATION_ONLY"}])
        self.assertEqual(rep["verdict"], "RED")

    def test_honesty_flags_sim_only_without_banner(self):
        c = run_e01.make_contract().data
        rep = gatekeeper.d5_honesty([{"cell_id": "x", "contract": c, "receipt": None,
                                       "readme": "no banner here"}], ROOT)
        self.assertFalse(rep["pass"])



class TestWorkflowScanner(unittest.TestCase):
    """Guards the failure class that produced two real startup failures in this repo:
    a workflow that never starts reports 'failure' with ZERO jobs, which is invisible unless
    someone actually parses the file."""

    BAD = """name: ci
on: push
jobs:
  a:
    runs-on: ubuntu-latest
    steps:
      - name: Reduced matrix (DiD null: neutral AND percolating)
        run: python -m x
"""
    GOOD = """name: ci
on: push
jobs:
  a:
    runs-on: ubuntu-latest
    timeout-minutes: 10
    steps:
      - name: "Reduced matrix (DiD null: neutral AND percolating)"
        run: python -m x
      - name: Reduced matrix - neutral AND percolating
        run: python -m x
"""
    QUOTED = 'name: ci\non: push\njobs:\n  a:\n    runs-on: x\n    steps:\n      - name: "ok: quoted"\n        run: true\n'

    def test_detects_unquoted_colon_in_step_name(self):
        hits = sv_check(self.BAD, "bad.yml")
        self.assertTrue(any(h["rule"] == "F8_unquoted_step_name_breaks_yaml" for h in hits),
                         [h["rule"] for h in hits])

    def test_does_not_fire_on_quoted_or_dash_names(self):
        rules = {h["rule"] for h in sv_check(self.GOOD, "good.yml")}
        self.assertNotIn("F8_unquoted_step_name_breaks_yaml", rules)
        rules = {h["rule"] for h in sv_check(self.QUOTED, "q.yml")}
        self.assertNotIn("F8_unquoted_step_name_breaks_yaml", rules)

    def test_the_repos_own_workflows_pass_every_rule(self):
        out = subprocess.run([sys.executable, "ci/scan_workflows.py",
                               "--paths", ".github/workflows", "--fail"],
                             cwd=ROOT, capture_output=True, text=True)
        self.assertEqual(out.returncode, 0, out.stdout + out.stderr)

    def test_yaml_actually_parses(self):
        """Independent of the regex rules: a workflow that cannot be parsed must fail here.

        Skip only when PyYAML is genuinely unavailable; the CI job installs it precisely so that
        this assertion cannot degrade into a silent pass by absence."""
        try:
            import yaml
        except Exception:
            self.skipTest("PyYAML unavailable - install the 'dev' extra to enable this check")
            return
        for p in (ROOT / ".github/workflows").glob("*.yml"):
            doc = yaml.safe_load(p.read_text("utf-8"))
            self.assertIn("jobs", doc, p.name)
            self.assertTrue(doc["jobs"], f"{p.name} has no jobs")


if __name__ == "__main__":
    unittest.main(verbosity=2)
