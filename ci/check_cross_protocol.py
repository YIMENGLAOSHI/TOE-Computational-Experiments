#!/usr/bin/env python3
"""Cross-protocol consistency probe.

The protocols in this repo share a model layer and quote each other's numbers: E05 grades against
E03e's ledger, E06 against E03e again, E03e against geometry E03d fixed. Those quotes are written by
different runners at different times, so they can drift apart while every individual receipt still
verifies. E05 caught one such drift by hand (a number I typed into prose that no tool produced),
which is the reason this check exists rather than a fifth such anecdote.

This is NOT a scientific test: it asserts nothing about the world, only that the committed artefacts
agree with each other. Every check that fires means either a stale artefact set or a document that
was written from memory instead of from data.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "experiments" / "E03"))
sys.path.insert(0, str(ROOT / "experiments" / "E03d"))

import importlib.util as _u                                    # noqa: E402


def _load(name, rel):
    spec = _u.spec_from_file_location(name, ROOT / rel)
    mod = _u.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def rd(p):
    return json.loads(Path(p).read_text("utf-8"))


def main() -> int:
    bad, ok = [], []

    def want(label, cond, detail=""):
        (ok if cond else bad).append(f"{label}{(' :: ' + detail) if detail and not cond else ''}")

    L = {}
    # Discovered from disk rather than listed by hand: the previous hard-coded tuple silently skipped
    # E03f/E08/E09/E09b - i.e. every protocol newer than the line that defined the list, which is the
    # same class of bug as a gate that cannot fail.
    for e in sorted(p.stem.replace("_summary", "") for p in
                     (ROOT / "evidence" / "ledgers").glob("*_summary.json")):
        p = ROOT / "evidence" / "ledgers" / f"{e}_summary.json"
        if p.exists():
            L[e] = rd(p)

    # --- 1. every ledger's preregistration hash must match the file on disk (freeze, re-checked)
    import hashlib
    for e, s in L.items():
        f = ROOT / "experiments" / e / "PREREGISTRATION.md"
        if not f.exists():
            continue
        h = hashlib.sha256(f.read_bytes()).hexdigest()
        want(f"{e}:prereg_hash_matches_disk", h == s.get("preregistration_sha256"),
             f"disk {h[:8]} vs ledger {str(s.get('preregistration_sha256'))[:8]}")

    # --- 2. E06 promises to grade against E03e's committed numbers, so those numbers must still be
    #        the ones E03e actually recorded (this is the quote most likely to go stale)
    e3e_cells_path = ROOT / "data" / "derived" / "E03e_cells.json"
    if "E03e" in L and e3e_cells_path.exists():
        cells = rd(e3e_cells_path)
        e05p = ROOT / "data" / "derived" / "E05_linear.json"
        if e05p.exists() and "E05" in L:
            e05 = rd(e05p)
            tgt = e05.get("measured_target", {})
            key = f"T{tgt.get('T')}|ax{tgt.get('axis')}|rho{tgt.get('rho')}"
            rung = cells.get(key, {}).get("per_m", {}).get(str(256), {})
            for field, cell_field in (("v_plus", "sup_vp0"), ("v_minus", "sup_vm0"),
                                       ("sup_R", "sup_R0")):
                want(f"E05.target.{field}==E03e.cell",
                     tgt.get(field) == rung.get(cell_field),
                     f"{tgt.get(field)} vs {rung.get(cell_field)}")
            if tgt.get("sup_R") and tgt.get("v_plus") and tgt.get("v_minus"):
                want("E05.target.sup_R_is_internally_consistent",
                     abs(tgt["v_plus"] / tgt["v_minus"] - tgt["sup_R"]) <= 1e-5)
            # the ledger E05 quotes must be the ledger that says PASS
            want("E05.quotes_a_passing_E03e", L["E03e"]["overall"]["state"] == "PASS",
                 L["E03e"]["overall"]["state"])
            want("E05.contract_matches_its_own_ledger",
                 e05.get("measured_target", {}).get("e03e_contract")
                 == L["E03e"].get("contract_sha256"),
                 f"{str(e05.get('measured_target', {}).get('e03e_contract'))[:8]} vs "
                 f"{str(L['E03e'].get('contract_sha256'))[:8]}")
        else:
            want("E05_linear_present", e05p.exists(), "missing data/derived/E05_linear.json")

    # --- 3. E03e's merged matrix must agree with the per-cell partials that produced it
    for p in sorted((ROOT / "data" / "derived").glob("E03e_cell_*.json")):
        c = rd(p)
        key = f"T{c['T']}|ax{c['axis']}|rho{c['rho']}"
        merged = rd(e3e_cells_path).get(key) if e3e_cells_path.exists() else None
        want(f"E03e.partial.{key}.in_merged_matrix", merged is not None)
        if merged:
            for m, r in c["per_m"].items():
                mr = merged["per_m"].get(str(m)) or {}
                for f in ("A0", "A1", "sup_R0", "sup_vp0", "sup_vm0"):
                    if r.get(f) is not None and mr.get(f) is not None:
                        want(f"E03e.partial.{key}.m{m}.{f}", r[f] == mr[f],
                             f"{r[f]} vs {mr[f]}")

    # --- 4. geometry invariants that E03d rev9/rev11 and E03e rely on must still hold everywhere
    D = _load("run_e03d", "experiments/E03d/run_e03d.py")
    for T in (12, 16, 20, 25):
        want(f"extent(T={T}).half_ge_t_end", D.extent(T) // 2 >= T + 2,
             f"extent {D.extent(T)} vs t_end {T + 2}")
    if (ROOT / "data" / "derived" / "E03d_cells.json").exists():
        dcells = rd(ROOT / "data" / "derived" / "E03d_cells.json")
        for k, c in dcells.items():
            want(f"E03d.{k}.extent_matches_rule", c["extent"] == D.extent(c["T"]),
                 f"{c['extent']} vs {D.extent(c['T'])}")

    # --- 5. receipts and indexes must not disagree about how many cells ran
    for e in L:
        ipath = ROOT / "evidence" / "ledgers" / f"{e}_receipt_index.json"
        if not ipath.exists():
            continue
        index = rd(ipath)
        # only the ACTIVE directory counts; superseded receipts live in a subdirectory and are
        # intentionally not part of the current per-protocol tally
        n = len([x for x in (ROOT / "evidence" / "receipts").glob(f"*_{e}-*.json")
                  if not x.name.endswith(".contract.json")])
        want(f"{e}:index_count_matches_disk", index.get("n_receipts") == n,
             f"index {index.get('n_receipts')} vs disk {n}")

    # --- 6. documents must quote numbers that exist in the artefacts. This rule exists because a
    # documentation patch once shipped two invented velocities (0.884726 / 0.730175) after the script
    # meant to correct them aborted on an assertion - the prose was written from memory, not data.
    # --- 6. documents must quote numbers that exist in the artefacts. Rule born from an incident:
    # a doc patch shipped invented velocities (0.884726 / 0.730175) after the script meant to
    # correct them aborted on an assertion. Numbers now have to be traceable to a ledger.
    e08p = ROOT / "evidence" / "ledgers" / "E08_summary.json"
    if e08p.exists():
        d = json.loads(e08p.read_text("utf-8"))
        docs_all = "".join((ROOT / x).read_text("utf-8")
                            for x in ("README.md", "reports/PROGRAM_STATUS.md"))
        # Data claims live in table rows; prose is allowed to *name* a retracted number (the erratum
        # entries do exactly that), so the ghost check is scoped to lines that present a value.
        docs = "\n".join(l for l in docs_all.splitlines() if l.startswith("|"))
        all_text = docs_all
        for m in ("256", "512"):
            row = d.get("arrivals", {}).get(m) or {}
            for field in ("v_plus", "v_minus", "sup_R_time"):
                v = row.get(field)
                if v is None:
                    continue
                # ledger keeps 0.73029 while prose may write 0.730290; accept both renderings
                present = (str(v) in all_text) or (f"{float(v):.6f}" in docs)
                want(f"E08.{field}@m{m}.quoted_in_docs", present, f"{v} absent from docs")
        # regression lock: the two fabricated values must never appear as data again (they may only
        # be named inside erratum prose, hence the table-row scope above)
        for ghost in ("0.884726", "0.730175"):
            want(f"E08.fabricated.{ghost}.absent_from_tables", ghost not in docs,
                  f"{ghost} is being quoted as data")

    print(f"cross-protocol consistency: {len(ok)} checks passed, {len(bad)} failed")
    for b in bad:
        print("  FAIL", b)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
