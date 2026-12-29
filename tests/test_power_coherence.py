"""Guards for the power-bar / decision-point audit (`toe_cx/power_coherence.py`, `ci/check_power_coherence.py`).

Why these tests exist
---------------------
E09f landed between two lines that were never compared: the decision rule said ``f_hi <= 0.5`` refutes
L, the power bar said ``delta_f <= 0.25`` before any judgement is allowed, and the m=512 interval
satisfied the first while failing the second. Refusing the verdict was correct procedure; writing the
two lines without noticing their relation was the defect. The audit is arithmetic and cheap, so the
thing that needed a guard is not its output but its **ability to disagree**: every test below that
matters flips one input and asserts that the verdict changes.

Two parsing habits are also locked in, because both were paid for earlier in this repository:
  * a ``null`` endpoint is *named* as withheld rather than dropped silently (E09c/E09d legitimately
    refuse to publish a fraction when the gap is unresolved);
  * the pairing of "power bar" with "decision point" is decided by an inequality (bar < decision
    point), not by string-matching claim ids - E09f's ``delta_f <= 0.7`` calibration band sits on the
    same quantity and would otherwise be read as a second power bar.
"""

import importlib.util
import json
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from toe_cx import power_coherence as PC                        # noqa: E402


def _load_ci():
    spec = importlib.util.spec_from_file_location("check_power_coherence",
                                                  ROOT / "ci" / "check_power_coherence.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


CHK = _load_ci()


def _ledger(name):
    return json.loads((ROOT / "evidence" / "ledgers" / f"{name}_summary.json").read_text("utf-8"))


class TestCoherenceArithmetic(unittest.TestCase):
    """The pure function, exercised on both sides of every threshold it contains."""

    def test_bar_equal_to_the_needed_halfwidth_is_coherent(self):
        a = PC.coherence(centre=0.0, half=0.1, decision=0.5, power_bar=0.5)
        self.assertEqual(a["verdict"], PC.COHERENT)
        self.assertFalse(a["swallowed"])
        self.assertEqual(a["swallow_zone"], 0.0)

    def test_stricter_bar_withholds_a_verdict_the_rule_had_earned(self):
        """The E09f shape: interval excludes 0.5, but the gate refuses at 0.25."""
        # half is delta_f itself: f in [c - delta_f, c + delta_f]
        a = PC.coherence(centre=-0.115758, half=0.486002, decision=0.5, power_bar=0.25)
        self.assertEqual(a["verdict"], PC.POWER_STRICTER)
        self.assertTrue(a["decision_met"])
        self.assertFalse(a["gate_met"])
        self.assertTrue(a["swallowed"])
        self.assertAlmostEqual(a["halfwidth_needed_to_exclude"], 0.615758, places=12)
        self.assertAlmostEqual(a["swallow_zone"], 0.615758 - 0.25, places=12)
        self.assertGreater(a["headroom"], 0.0)            # room left before the rule would stop firing

    def test_stricter_bar_is_idle_when_the_rule_is_not_met(self):
        """The E09d shape: at m=256 neither line is met, so nothing is swallowed."""
        a = PC.coherence(centre=-0.555163, half=1.184103, decision=0.5, power_bar=0.25)
        self.assertEqual(a["verdict"], PC.POWER_STRICTER)
        self.assertFalse(a["decision_met"])
        self.assertFalse(a["swallowed"])
        self.assertLess(a["headroom"], 0.0)               # the interval overlaps the decision point

    def test_slacker_gate_is_not_evidence(self):
        a = PC.coherence(centre=0.0, half=0.6, decision=0.5, power_bar=0.8)
        self.assertEqual(a["verdict"], PC.POWER_SLACKER)
        self.assertTrue(a["gate_met"])
        self.assertFalse(a["decision_met"])
        self.assertIn("not evidence", a["note"])

    def test_slacker_gate_both_lines_met_credits_the_rule(self):
        a = PC.coherence(centre=0.0, half=0.4, decision=0.5, power_bar=0.8)
        self.assertEqual(a["verdict"], PC.POWER_SLACKER)
        self.assertTrue(a["gate_met"] and a["decision_met"])
        self.assertIn("rule carried the verdict", a["note"])

    def test_interval_may_exclude_the_decision_point_from_above(self):
        a = PC.coherence(centre=1.0, half=0.2, decision=0.5, power_bar=0.25)
        self.assertTrue(a["decision_met"])                # 1.0 - 0.2 = 0.8 > 0.5

    def test_point_estimate_on_the_decision_point_is_degenerate(self):
        a = PC.coherence(centre=0.5, half=0.0, decision=0.5, power_bar=0.25)
        self.assertEqual(a["verdict"], PC.DEGENERATE)
        self.assertIn("no symmetric interval", a["note"])

    def test_width_is_twice_the_halfwidth(self):
        a = PC.coherence(centre=0.0, half=0.3, decision=0.5, power_bar=0.6)
        self.assertAlmostEqual(a["width"], 0.6, places=12)


class TestSensitivity(unittest.TestCase):
    """The E09b disease, in both directions and at the boundary."""

    def test_bar_narrower_than_the_effect_is_resolvable(self):
        a = PC.sensitivity(bar=0.01, effect=0.017755)
        self.assertEqual(a["verdict"], "resolvable")
        self.assertTrue(a["resolvable"])

    def test_bar_equal_to_the_effect_is_already_uninformative(self):
        a = PC.sensitivity(bar=0.017755, effect=0.017755)
        self.assertEqual(a["verdict"], "uninformative")
        self.assertFalse(a["resolvable"])

    def test_bar_wider_than_the_effect_is_uninformative(self):
        a = PC.sensitivity(bar=0.04, effect=0.017755)
        self.assertEqual(a["verdict"], "uninformative")
        self.assertGreater(a["bar_over_effect"], 2.0)

    def test_zero_effect_is_rejected_rather_than_graded(self):
        with self.assertRaises(ValueError):
            PC.sensitivity(bar=0.01, effect=0.0)


class TestRejectionMargin(unittest.TestCase):
    """Refutations are the class where a power bar is irrelevant."""

    def test_observation_beyond_the_bar_is_robust(self):
        a = PC.rejection_margin(observed=0.941406, bar=0.164609)
        self.assertEqual(a["verdict"], "robust")
        self.assertTrue(a["robust"])
        self.assertIn("power is irrelevant", a["note"])

    def test_observation_inside_the_bar_is_not_a_refutation(self):
        a = PC.rejection_margin(observed=0.05, bar=0.164609)
        self.assertEqual(a["verdict"], "not_refuted")

    def test_nonpositive_bar_is_rejected(self):
        with self.assertRaises(ValueError):
            PC.rejection_margin(observed=0.1, bar=0.0)


class TestRepoAudit(unittest.TestCase):
    """The audit against the committed artefacts must run, must find the known rows, and must be
    sensitive to a moved bar."""

    @classmethod
    def setUpClass(cls):
        cls.audit = CHK.build()

    def test_no_failures_against_committed_artefacts(self):
        self.assertEqual(self.audit["failures"], [])

    def test_decision_machinery_is_read_from_contracts(self):
        m = self.audit["decision_machinery"]
        self.assertTrue(m, "no contract in evidence/receipts declares a decision rule")
        self.assertEqual({(x["decision"], x["power_bar"]) for x in m}, {(0.5, 0.25)})

    def test_e09f_rung_is_the_swallowed_one_and_only_that_one(self):
        swallowed = [(r["protocol"], r["branch"]) for r in self.audit["coherence"]
                     if r["audit"] and r["audit"]["swallowed"]]
        self.assertEqual(swallowed, [("E09f", "fine_m512")],
                         f"swallowed rows changed: {swallowed}")
        row = next(r for r in self.audit["coherence"] if r["branch"] == "fine_m512")
        self.assertLessEqual(row["f_hi"], 0.5)
        self.assertGreater(row["audit"]["width"], 0.25)

    def test_withheld_fraction_is_named_rather_than_dropped(self):
        skipped = [r for r in self.audit["coherence"] if r.get("skipped")]
        self.assertEqual([(r["protocol"], r["branch"]) for r in skipped],
                         [("E09d", "resolution_branches.extremal_1_over_W")])
        self.assertTrue(skipped[0]["why"])

    def test_e09e_rung_closes_the_swallow_zone(self):
        """The audit must see E09e, the run that made both lines meet.

        Its first version listed ledgers by hand ("E09d","E09f") and therefore skipped exactly the
        protocol that answers the audit's own question. Discovery is from disk now; this asserts the
        discovered row really carries decision_met and gate_met together.
        """
        rows = {r["branch"]: r["audit"] for r in self.audit["coherence"]
                if r.get("audit") and r["protocol"] == "E09e"}
        if "fine_m1024" not in rows:
            self.skipTest("E09e ledger not present")
        a = rows["fine_m1024"]
        self.assertTrue(a["decision_met"] and a["gate_met"])
        self.assertFalse(a["swallowed"])
        self.assertLessEqual(a["half"], 0.25)

    def test_historical_rows_are_reported_and_unchanged(self):
        by = {s["criterion"]: s["audit"] for s in self.audit["sensitivity"]}
        self.assertEqual(sorted(by), ["E08-G1", "E09b-B2"])
        for crit in ("E08-G1", "E09b-B2"):
            self.assertEqual(by[crit]["verdict"], "uninformative")
        self.assertEqual({r["criterion"] for r in self.audit["rejection"]}, {"E09-S2a"})
        self.assertEqual(self.audit["rejection"][0]["audit"]["verdict"], "robust")
        # the audit reports, it does not adjudicate: E09b stays inconclusive and E08's G1 verdict
        # (which the ledger records as a pass on "no contradiction") is left where it was
        self.assertEqual(_ledger("E09b")["overall"]["classification"], "inconclusive")
        self.assertTrue(_ledger("E08")["judgement"]["G"]["G1"]["pass"])

    def test_moving_the_bar_changes_the_verdict(self):
        """Reverse control: with B raised to the half-width the rule needs, the swallow disappears."""
        row = next(r for r in self.audit["coherence"] if r["branch"] == "fine_m512")
        c, h = row["audit"]["centre"], row["audit"]["half"]
        loose = PC.coherence(c, h, 0.5, 0.62)
        self.assertFalse(loose["swallowed"])
        self.assertEqual(loose["verdict"], PC.POWER_SLACKER)
        tight = PC.coherence(c, h, 0.5, 0.40)
        self.assertTrue(tight["swallowed"])                # still refuses, still stricter
        self.assertEqual(tight["verdict"], PC.POWER_STRICTER)
        # and moving the decision point below the interval's upper end stops the rule firing at all
        moved = PC.coherence(c, h, 0.20, 0.25)
        self.assertFalse(moved["decision_met"])

    def test_committed_artefacts_are_current(self):
        out = subprocess.run([sys.executable, "ci/check_power_coherence.py", "--check"],
                             cwd=ROOT, capture_output=True, text=True, timeout=300)
        self.assertEqual(out.returncode, 0, out.stdout + out.stderr[-400:])

    def test_freshness_comparison_is_sensitive(self):
        """`--check` is a byte comparison; prove the comparison notices a changed audit."""
        js = json.dumps(self.audit, ensure_ascii=False, indent=1, sort_keys=True) + "\n"
        committed = (ROOT / "evidence" / "ledgers" / "power_coherence.json").read_text("utf-8")
        self.assertEqual(js, committed)
        mutated = dict(self.audit)
        mutated["findings"] = mutated["findings"][:-1]
        self.assertNotEqual(json.dumps(mutated, ensure_ascii=False, indent=1, sort_keys=True) + "\n",
                            committed)


class TestProgramStatusQuotesTheAudit(unittest.TestCase):
    """The prose must carry numbers the script produced (rule: docs never get hand-typed numbers)."""

    def test_section_4n_quotes_the_generated_numbers(self):
        body = (ROOT / "reports" / "PROGRAM_STATUS.md").read_text("utf-8")
        self.assertIn("## 4n.", body, "the section that explains this audit is gone")
        sec = body.split("## 4n.", 1)[1].split("## 5.", 1)[0]
        audit = CHK.build()
        row = next(r for r in audit["coherence"] if r.get("branch") == "fine_m512")["audit"]
        quoted = {
            "中心": f"{row['centre']:.6f}",
            "半宽": f"{row['half']:.6f}",
            "|d-c|": f"{row['halfwidth_needed_to_exclude']:.6f}",
            "吞掉区": f"{row['swallow_zone']:.6f}",
            "B/需要": f"{row['bar_over_need']:.3f}",
        }
        for label, text in quoted.items():
            self.assertIn(text, sec, f"§4n no longer quotes the {label} ({text})")
        for s_row in audit["sensitivity"]:
            self.assertIn(f"{s_row['audit']['bar_over_effect']:.3f}", sec,
                          f"§4n no longer quotes {s_row['criterion']}'s ratio")
        # reverse control: a wrong rendering must be absent, so the check above is not vacuous
        self.assertNotIn(f"{row['swallow_zone'] + 0.1:.6f}", sec)

    def test_readme_lists_the_audit_command(self):
        body = (ROOT / "README.md").read_text("utf-8")
        self.assertIn("ci/check_power_coherence.py", body)


if __name__ == "__main__":
    unittest.main()
