"""EvidenceAdapter: claim binding, five-state verdicts, append-only ledgers.

The verdict function is deliberately dumb and total - integrity problems always win
over numeric results, because a beautiful number produced by an unfrozen protocol is
not evidence (plan 7.6). Promotion ceilings are derived from the contract, so a
simulation run cannot self-award E2/E3 grades (plan 4.1 / 十).
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any, Mapping, Sequence

from .contract import RECEIPT_SCHEMA, Contract, utcnow
from .hashing import canonical_json, sha256_file, sha256_json
from .schema_validator import validate

ROOT = Path(__file__).resolve().parent.parent
RECEIPTS = ROOT / "evidence" / "receipts"
FALSIFIED = ROOT / "FALSIFIED_CLAIMS"
NEGATIVE = ROOT / "evidence" / "ledgers" / "negative_results.jsonl"


class State(str, Enum):
    PASS = "PASS"
    FAIL = "FAIL"
    KILL = "KILL"
    INCONCLUSIVE = "INCONCLUSIVE"
    QUARANTINED = "QUARANTINED"


class Classification(str, Enum):
    """Claim-level outcome, one of the four admissible words (plan 7.6)."""
    SUPPORTED = "supported"
    REJECTED = "rejected"
    INCONCLUSIVE = "inconclusive"
    QUARANTINED = "quarantined"


class FailureType(str, Enum):
    CONJECTURE = "conjecture_wrong"
    DEFINITION = "definition_wrong"
    FORMALISM = "formalism_wrong"
    TOOL = "tool_wrong"


@dataclass
class Verdict:
    state: State
    classification: Classification
    reasons: list[str] = field(default_factory=list)
    failure_type: str | None = None
    grade_allowed: str = "E4_local_numeric"

    def as_dict(self) -> dict[str, Any]:
        return {"state": self.state.value, "claim_classification": self.classification.value,
                "reasons": self.reasons, "grade_allowed": self.grade_allowed,
                "failure_type": self.failure_type}


class IntegrityError(RuntimeError):
    pass


class EvidenceAdapter:
    def __init__(self, contract: Contract, *, falsified_dir: Path | None = None,
                 negative_ledger: Path | None = None):
        self.contract = contract
        self.bound: list[dict[str, str]] = []
        self.falsified_dir = Path(falsified_dir) if falsified_dir else FALSIFIED
        self.negative_ledger = Path(negative_ledger) if negative_ledger else NEGATIVE

    # --------------------------------------------------------------- binding
    def bind_claim(self, claim_id: str, equation_id: str, result_id: str) -> dict[str, str]:
        for f, v in (("claim_id", claim_id), ("equation_id", equation_id), ("result_id", result_id)):
            if not v or not isinstance(v, str):
                raise IntegrityError(f"bind_claim: {f} must be a non-empty string")
        rec = {"claim_id": claim_id, "equation_id": equation_id, "result_id": result_id}
        if rec not in self.bound:
            self.bound.append(rec)
        return rec

    # ------------------------------------------------------------ promotion cap
    def grade_ceiling(self) -> tuple[str, list[str]]:
        ev = self.contract.data["evidence_design"]
        prov = self.contract.param_provenance()
        reasons: list[str] = []
        cap = "E1_analytic"
        order = ["E5_literature", "E4_local_numeric", "E3_instrument", "E2_rig", "E1_analytic"]
        declared = ev["evidence_level"]
        cap = declared
        if ev.get("sim_only"):
            if order.index(cap) > order.index("E4_local_numeric"):
                cap = "E4_local_numeric"
            reasons.append("sim_only=true caps the grade at E4_local_numeric")
        if any(v == "assumed" for v in prov.values()):
            if order.index(cap) > order.index("E4_local_numeric"):
                cap = "E4_local_numeric"
            reasons.append("assumed-provenance parameters present: "
                           + ",".join(sorted(k for k, v in prov.items() if v == "assumed")))
        if any(v == "synthetic" for v in prov.values()) and cap in ("E1_analytic", "E3_instrument"):
            reasons.append("synthetic fixture data used - must be labelled, not promoted")
        return cap, reasons

    # ---------------------------------------------------------------- classify
    def classify(self, cell: Mapping[str, Any], protocol: Mapping[str, Any] | None = None) -> Verdict:
        """cell = {integrity, convergence, metrics[{metric_name,verdict}], controls}."""
        reasons: list[str] = []
        cap, cap_reasons = self.grade_ceiling()
        reasons += cap_reasons
        integ = cell.get("integrity", {})
        hard_flags = [k for k in ("prereg_sha_ok", "code_version_pinned", "seeds_locked", "schema_valid")
                      if not integ.get(k)]
        if hard_flags:
            return Verdict(State.QUARANTINED, Classification.QUARANTINED,
                           reasons + [f"integrity failure: {', '.join(hard_flags)}"],
                           FailureType.TOOL.value, cap)
        nc_bad = [c["name"] for c in cell.get("controls", {}).get("negative_controls", []) if not c["ok"]]
        if nc_bad:
            return Verdict(State.QUARANTINED, Classification.QUARANTINED,
                           reasons + [f"negative control(s) did not fire: {', '.join(nc_bad)} - "
                                      "checker may be idle (tool_wrong)"],
                           FailureType.TOOL.value, cap)
        conv = cell.get("convergence", {})
        if conv and conv.get("pass") is False:
            return Verdict(State.INCONCLUSIVE, Classification.INCONCLUSIVE,
                           reasons + [f"numerical convergence not reached "
                                       f"(rel change {conv.get('max_relative_change')} "
                                       f"over tol {conv.get('tolerance')})"],
                           None, cap)
        ind = conv.get("independent_implementation") or {}
        if ind and ind.get("pass") is False:
            return Verdict(State.QUARANTINED, Classification.QUARANTINED,
                           reasons + [f"independent implementation disagrees by {ind.get('max_abs_diff')} "
                                      f"> tol {ind.get('agreement_tol')}"],
                           FailureType.TOOL.value, cap)

        states = [m["verdict"] for m in cell.get("metrics", [])]
        if not states:
            return Verdict(State.INCONCLUSIVE, Classification.INCONCLUSIVE,
                           reasons + ["no metrics recorded"], None, cap)
        if "KILL" in states:
            k = [m["metric_name"] for m in cell["metrics"] if m["verdict"] == "KILL"]
            ft = (protocol or {}).get("kill_failure_type", FailureType.CONJECTURE.value)
            return Verdict(State.KILL, Classification.REJECTED,
                           reasons + [f"frozen kill line breached by {k}"], ft, cap)
        if "FAIL" in states:
            f = [m["metric_name"] for m in cell["metrics"] if m["verdict"] == "FAIL"]
            ft = (protocol or {}).get("fail_failure_type", FailureType.CONJECTURE.value)
            return Verdict(State.FAIL, Classification.REJECTED,
                           reasons + [f"pre-registered thresholds failed: {f}"], ft, cap)
        if "INCONCLUSIVE" in states:
            i = [m["metric_name"] for m in cell["metrics"] if m["verdict"] == "INCONCLUSIVE"]
            return Verdict(State.INCONCLUSIVE, Classification.INCONCLUSIVE,
                           reasons + [f"interval too wide / under-powered: {i}"], None, cap)
        return Verdict(State.PASS, Classification.SUPPORTED,
                       reasons + ["all frozen thresholds passed within tolerance"], None, cap)

    # ---------------------------------------------------------------- receipts
    def build_receipt(self, receipt: dict[str, Any]) -> dict[str, Any]:
        receipt = dict(receipt)
        receipt.setdefault("schema_version", "0.1.0")
        receipt["contract_sha256"] = self.contract.sha256()
        receipt.setdefault("bound_claims", self.bound)
        v = receipt["verdict"]
        v["grade_allowed"] = v.get("grade_allowed") or self.grade_ceiling()[0]
        errs = validate(receipt, RECEIPT_SCHEMA)
        if errs:
            raise IntegrityError("receipt invalid:\n  - " + "\n  - ".join(errs))
        if not self.contract.prereg_matches_disk():
            raise IntegrityError("PREREGISTRATION.md changed after the contract was frozen - "
                                 "receipt refused (thresholds may not move after seeing results)")
        return receipt

    def write_receipt(self, receipt: dict[str, Any], *, out_dir: Path | None = None) -> Path:
        r = self.build_receipt(receipt)
        out = Path(out_dir or RECEIPTS)
        out.mkdir(parents=True, exist_ok=True)
        exp = r["contract_sha256"][:8]
        name = f"{exp}_{_safe(r['cell_id'])}.json"
        p = out / name
        if p.exists() and sha256_file(p) != sha256_json(r):
            # append-only intent: never lose a prior receipt, but allow a corrected re-emission
            # as an explicitly superseded version
            old_dir = out / "superseded"
            old_dir.mkdir(exist_ok=True)
            prior = json.loads(p.read_text("utf-8"))
            stamp = str(prior.get("supersedes_seq", 0) + 1)
            (old_dir / f"{p.stem}.v{stamp}.json").write_text(p.read_text("utf-8"), "utf-8")
            r["supersedes_seq"] = int(stamp)
        else:
            r.setdefault("supersedes_seq", 0)
        p.write_text(canonical_json(r) + "\n", "utf-8")
        if r["verdict"]["state"] in (State.FAIL.value, State.KILL.value):
            self.register_counterexample(r)
        return p

    # ----------------------------------------------------------------- ledgers
    def register_counterexample(self, receipt: Mapping[str, Any]) -> Path:
        """Append-only falsified ledger - plan 4.4. Failure type must be classified
        (猜想错 / 口径错 / 形式错 / 工具错) so a falsification is not vague."""
        self.falsified_dir.mkdir(parents=True, exist_ok=True)
        self.negative_ledger.parent.mkdir(parents=True, exist_ok=True)
        vid = receipt["contract_sha256"][:10]
        rec = {
            "falsified_id": f"FC-{vid}",
            "claim_id": self.contract.data["identity"]["theory_claim_id"],
            "experiment_id": self.contract.data["identity"]["experiment_id"],
            "preregistration_sha256": self.contract.data["prediction_freeze"]["preregistration_sha256"],
            "frozen_criteria": self.contract.data["prediction_freeze"]["predictions"],
            "inputs_sha256": receipt["inputs"]["sha256"],
            "seeds": receipt["inputs"].get("seeds", [])[:12],
            "failed_metrics": [m for m in receipt["metrics"] if m["verdict"] in ("FAIL", "KILL")],
            "failure_type": receipt["verdict"].get("failure_type"),
            "reproduce": f"python -m experiments.E01.run_e01 --cell {receipt['cell_id']}",
            "recorded_at_utc": utcnow(),
            "disposition": receipt["verdict"]["reasons"][0] if receipt["verdict"]["reasons"] else "",
        }
        target = self.falsified_dir / f"{rec['falsified_id']}.json"
        if target.exists():
            if json.loads(target.read_text("utf-8"))["preregistration_sha256"] != rec["preregistration_sha256"]:
                raise IntegrityError(f"{target.name} already records a different pre-registration")
            return target
        target.write_text(canonical_json(rec) + "\n", "utf-8")
        with open(self.negative_ledger, "a", encoding="utf-8") as fh:
            fh.write(canonical_json({"falsified_id": rec["falsified_id"],
                                     "cell_id": receipt["cell_id"],
                                     "state": receipt["verdict"]["state"],
                                     "at": rec["recorded_at_utc"]}) + "\n")
        return target


def _safe(s: str) -> str:
    return "".join(c if c.isalnum() or c in "-._" else "_" for c in s)[:120]
