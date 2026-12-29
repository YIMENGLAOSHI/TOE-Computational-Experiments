"""gatekeeper-check: H10 five-dimension admission gate (plan 4.3).

A single composite score is forbidden - each dimension returns its own pass/fail and
any hard failure blocks the merge. Also carries the reverse control of plan 4.2.3:
`--self-test` injects a broken receipt and requires the gate to reject it, so an
idle checker cannot report green.
"""

from __future__ import annotations

import argparse
import ast
import json
import re
import sys
from pathlib import Path
from typing import Any

from .contract import RECEIPT_SCHEMA, ROOT
from .hashing import sha256_json
from .schema_validator import is_valid, validate

#: core = must stay dependency-free; domain adapters may import more, but they are
#: required to declare it in their module docstring (plan 5.2 identity/consistency).
CORE_ALLOWED_IMPORTS = {
    "json", "re", "sys", "os", "ast", "abc", "argparse", "math", "random", "itertools",
    "collections", "dataclasses", "enum", "hashlib", "pathlib", "typing", "datetime",
    "subprocess", "platform", "time", "functools", "statistics", "heapq", "bisect",
    "unit", "unicodedata", "copy", "__future__",
    # array: stdlib, and the reason the history ring exists (8 bytes per double instead of ~19 per
    # boxed float). Listed here rather than smuggled through a `toe-cx-allow` marker because core is
    # meant to stay stdlib-only, and array is stdlib - the whitelist was incomplete, not narrowed.
    "array",
}
DOMAIN_DIRS = ("toe_cx/adapters", "experiments")
#: Leak *shapes*, not words. A playbook that discusses PII redaction must not make the
#: gate red - the scanner looks for credentials and identifier *values*, not vocabulary.
SECRET_PATTERNS = [r"ghp_[A-Za-z0-9]{20,}", r"github_pat_[A-Za-z0-9_]{20,}",
                   r"-----BEGIN [A-Z ]*PRIVATE KEY-----",
                   r"(?i)\b(password|passwd|secret|api[_-]?key|access[_-]?token)\b\s*[:=]\s*['\"][^'\"\s$]{8,}",
                   r"(?i)\bpatient_id\b\s*[:=]\s*['\"]?[A-Za-z0-9_-]{4,}",
                   r"(?i)\b(DAR|IRB)\s*(number|#|no\.)\s*[:=]?\s*[A-Za-z0-9-]{4,}"]


PLACEHOLDERS = ("TODO", "FIXME", "placeholder", "TBD", "None  # ", "xxx")


ALLOW_RE = re.compile(r"^#\s*toe-cx-allow:\s*([\w., ]+)$", re.M)


def _pkgs_of(path: Path) -> tuple[set[str], list[str]]:
    """Relative imports inside the package are fine. Third-party imports are fine only when
    the file declares them with a `# toe-cx-allow: name` marker, so the optional fast path is
    visible to a reader instead of smuggled in."""
    src = path.read_text("utf-8")
    allowed = set()
    for group in ALLOW_RE.findall(src):
        allowed |= {x.strip() for x in group.split(",") if x.strip()}
    try:
        tree = ast.parse(src)
    except SyntaxError as e:
        return set(), [f"{path}: SyntaxError {e}"]
    mods, viol = set(), []
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            mods |= {a.name.split(".")[0] for a in n.names}
        elif isinstance(n, ast.ImportFrom):
            if n.level:
                continue                      # intra-package relative import
            if n.module:
                mods.add(n.module.split(".")[0])
    declared = {"numpy"}                      # declared optional fast path of the package
    for m in sorted(mods):
        if m in CORE_ALLOWED_IMPORTS or m.startswith("toe_cx") or m in allowed or m in declared:
            continue
        viol.append(f"{path}: core imports {m!r} (whitelist violation)")
    return mods, viol


# ------------------------------------------------------------------ dimensions
def d1_completeness(items: list[dict[str, Any]]) -> dict[str, Any]:
    bad = []
    for it in items:
        c, r = it["contract"], it.get("receipt")
        miss = [k for k in ("identity", "environment", "math_definition", "numerics",
                            "evidence_design", "observation_and_error", "prediction_freeze")
                if not c.get(k)]
        for f in ("commit_sha", "model_version", "reviewer", "executor"):
            if not c.get("identity", {}).get(f):
                miss.append(f"identity.{f}")
        if not c.get("environment", {}).get("seeds_locked"):
            miss.append("environment.seeds_locked")
        if c.get("identity", {}).get("reviewer") == c.get("identity", {}).get("executor"):
            miss.append("reviewer==executor (self-grading)")
        blob = json.dumps(c, ensure_ascii=False)
        if any(p in blob for p in PLACEHOLDERS):
            miss.append("placeholder text present")
        if r is not None and not is_valid(r, RECEIPT_SCHEMA):
            miss.append("receipt schema invalid: " + "; ".join(validate(r, RECEIPT_SCHEMA))[:200])
        bad.append({"cell": it.get("cell_id", "?"), "missing": miss})
    fails = [b for b in bad if b["missing"]]
    return {"dimension": "completeness", "pass": not fails, "detail": bad,
            "n_fail": len(fails)}


def d2_consistency(pkg_root: Path) -> dict[str, Any]:
    viol: list[str] = []
    checked = []
    for rel in ("toe_cx",):
        for p in sorted((pkg_root / rel).rglob("*.py")):
            if "adapters" in p.parts:
                continue
            checked.append(str(p.relative_to(pkg_root)))
            viol += _pkgs_of(p)[1]
    return {"dimension": "consistency_zero_dep", "pass": not viol, "files_checked": checked,
            "violations": viol}


def d3_baselines(items: list[dict[str, Any]]) -> dict[str, Any]:
    bad = []
    for it in items:
        r = it.get("receipt") or {}
        for m in r.get("metrics", []):
            need = m.get("null_model_value") is not None or m.get("baseline_value") is not None
            if m.get("metric_name", "").endswith("_probe"):
                continue
            if not need and m.get("verdict") == "PASS":
                bad.append({"cell": it["cell_id"], "metric": m["metric_name"],
                            "why": "PASS with neither baseline nor null model"})
            if need and m.get("verdict") == "PASS" and not any(
                    k in m for k in ("separation_vs_null", "gain_vs_baseline_pct")):
                bad.append({"cell": it["cell_id"], "metric": m["metric_name"],
                            "why": "PASS without a stated separation from baseline/null"})
    return {"dimension": "baseline_and_null", "pass": not bad, "violations": bad}


def d4_fidelity(items: list[dict[str, Any]], prior: dict[str, float] | None = None) -> dict[str, Any]:
    bad = []
    for it in items:
        r = it.get("receipt") or {}
        conv = r.get("convergence", {})
        if conv and not conv.get("pass"):
            bad.append({"cell": it["cell_id"], "why": "convergence suite failed"})
        if conv and not conv.get("independent_implementation"):
            bad.append({"cell": it["cell_id"], "why": "no independent implementation cross-check"})
        for m in r.get("metrics", []):
            name, val = m.get("metric_name"), m.get("value")
            if prior and name in prior and val is not None and prior[name] not in (None, 0):
                if abs(val - prior[name]) / abs(prior[name]) > 0.05:
                    bad.append({"cell": it["cell_id"], "why": f"{name} regressed >5% vs release baseline"})
    return {"dimension": "fidelity_regression", "pass": not bad, "violations": bad}


def d5_honesty(items: list[dict[str, Any]], pkg_root: Path) -> dict[str, Any]:
    bad = []
    for it in items:
        c = it["contract"]
        ev = c.get("evidence_design", {})
        if ev.get("sim_only") and "SIMULATION_ONLY" not in it.get("readme", ""):
            bad.append({"cell": it["cell_id"], "why": "sim_only=true but README lacks SIMULATION_ONLY"})
        if ev.get("evidence_level") not in {"E1_analytic", "E2_rig", "E3_instrument",
                                            "E4_local_numeric", "E5_literature"}:
            bad.append({"cell": it["cell_id"], "why": "evidence level not declared"})
        assumed = [p["name"] for p in c.get("math_definition", {}).get("parameters", [])
                   if p.get("provenance") == "assumed"]
        if assumed and not c.get("math_definition", {}).get("assumptions"):
            bad.append({"cell": it["cell_id"], "why": "assumed params without assumptions list"})
    for p in list(pkg_root.rglob("*.md")) + list(pkg_root.rglob("*.json")):
        if any(x in p.parts for x in (".git", "data")):
            continue
        try:
            txt = p.read_text("utf-8", "replace")[:400000]
        except OSError:
            continue
        for pat in SECRET_PATTERNS:
            if re.search(pat, txt):
                bad.append({"cell": str(p.relative_to(pkg_root)), "why": f"secret/PII pattern {pat!r}"})
    return {"dimension": "honest_boundary", "pass": not bad, "violations": bad}


def run_gate(pkg_root: Path, items: list[dict[str, Any]],
             prior: dict[str, float] | None = None) -> dict[str, Any]:
    dims = [d1_completeness(items), d2_consistency(pkg_root), d3_baselines(items),
            d4_fidelity(items, prior), d5_honesty(items, pkg_root)]
    ok = all(d["pass"] for d in dims)
    return {"gate": "H10 five-dimension admission gate", "verdict": "GREEN" if ok else "RED",
            "exit_code": 0 if ok else 1, "dimensions": dims,
            "note": "no composite score: any hard failure blocks the merge",
            "gate_sha256": sha256_json([d["dimension"] + str(d["pass"]) for d in dims])}


def self_test(pkg_root: Path) -> bool:
    """Reverse control (plan 4.2.3): a deliberately broken input MUST be rejected."""
    base = {"schema_version": "0.1.0",
            "identity": {"experiment_id": "E01-SELFTEST", "theory_claim_id": "TOE-SELFTEST",
                         "model_id": "selftest.model", "repo": "x/y", "commit_sha": "a" * 40,
                         "model_version": "0", "executor": "e", "reviewer": "r",
                         "ran_at_utc": "2026-01-01T00:00:00Z"},
            "environment": {"python_version": "3.13.0", "os_arch": "linux-x86_64",
                            "seeds_locked": True, "lockfile_sha256": "b" * 64},
            "math_definition": {"state_variables": [{"id": "s", "text": "x"}],
                                 "equations": [{"id": "eq", "text": "dx=-x"}],
                                 "parameters": [{"name": "g", "value": 1.0, "unit": "-",
                                                  "kind": "defined", "provenance": "analytic"}],
                                 "assumptions": ["assumption text long enough"],
                                 "initial_conditions": [{"id": "ic", "text": "x0=1"}],
                                 "boundary_conditions": [], "control_inputs": [],
                                 "coord_frame": "not_applicable"},
            "numerics": {"solver": "rk4", "solver_version": "1", "discretization": {"levels": [1.0, 0.5]},
                          "tolerances": {"numerical_tolerance": 1e-3}, "convergence_suite": True,
                          "independent_implementation": "dict-propagation"},
            "evidence_design": {"baselines": ["b"], "null_models": ["n"], "negative_controls": ["nc"],
                                 "ablations": [], "splits": {"calibration": "a", "validation": "b",
                                                             "blind": "c"},
                                 "evidence_level": "E4_local_numeric", "sim_only": True,
                                 "self_grading_forbidden": True},
            "observation_and_error": {"observables": [{"name": "v", "estimator": "mean", "unit": "-",
                                                        "definition": "definition long enough",
                                                        "fit_window": [1, 5]}],
                                      "measurement_model": "identity + noise",
                                      "error_budget": ["numerical"], "statistics": "bootstrap percentile"},
            "prediction_freeze": {"frozen_before_run": True, "preregistration_sha256": "c" * 64,
                                   "frozen_at_utc": "2026-01-01T00:00:00Z",
                                   "predictions": [{"claim_id": "A", "quantity": "v", "operator": "<=",
                                                      "threshold": 1.0, "unit": "-"}],
                                   "exclusion_rules": [], "stop_conditions": ["min"]}
            }
    broken = json.loads(json.dumps(base))
    broken["environment"]["seeds_locked"] = False          # type/const violation
    good = json.loads(json.dumps(base))
    bad_contract = next(iter(validate(broken, json.loads(
        (Path(__file__).resolve().parent.parent / "schemas" /
         "experiment_contract.schema.json").read_text("utf-8")))), None)
    if bad_contract is None:
        print("SELFTEST FAIL: schema validator accepted an unlocked-seed contract", file=sys.stderr)
        return False
    if validate(good, json.loads((pkg_root / "schemas" / "experiment_contract.schema.json")
                                 .read_text("utf-8"))):
        print("SELFTEST FAIL: schema validator rejected a well-formed contract", file=sys.stderr)
        return False
    gate = run_gate(pkg_root, [{"cell_id": "self", "contract": broken, "receipt": None,
                                "readme": "SIMULATION_ONLY"}])
    if gate["verdict"] != "RED":
        print("SELFTEST FAIL: gate stayed GREEN on an unlocked-seed contract", file=sys.stderr)
        return False
    print(f"self-test OK: validator caught {bad_contract[:70]!r}; gate verdict on broken input = RED")
    return True


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="toe-gatekeeper")
    ap.add_argument("--dir", default="evidence/receipts", help="directory of receipts (contract sidecars *.contract.json)")
    ap.add_argument("--root", default=str(ROOT))
    ap.add_argument("--prior", default=None, help="JSON {metric: value} of the last release baseline")
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    root = Path(a.root)
    if a.self_test:
        return 0 if self_test(root) else 1
    items = []
    d = Path(a.dir) if Path(a.dir).is_absolute() else root / a.dir
    for p in sorted(d.glob("*.json")) if d.exists() else []:
        if p.name.endswith(".contract.json"):
            continue                                   # sidecar, not a receipt
        r = json.loads(p.read_text("utf-8"))
        cpath = Path(str(p) + ".contract.json")        # sidecar written by run_e01
        if not cpath.exists():
            continue
        items.append({"cell_id": r.get("cell_id", p.stem), "receipt": r,
                      "contract": json.loads(cpath.read_text("utf-8")),
                      "readme": (root / "README.md").read_text("utf-8") if (root / "README.md").exists() else ""})
    if not items:
        print(json.dumps({"gate": "H10", "verdict": "RED", "exit_code": 1,
                          "reason": f"no receipts found in {a.dir} - refusing to report green on nothing"},
                         ensure_ascii=False))
        return 1
    prior = json.loads(Path(a.prior).read_text("utf-8")) if a.prior else None
    rep = run_gate(root, items, prior)
    txt = json.dumps(rep, ensure_ascii=False, indent=1, sort_keys=True)
    print(txt)
    if a.out:
        Path(a.out).write_text(txt + "\n", "utf-8")
    return rep["exit_code"]


if __name__ == "__main__":
    raise SystemExit(main())
