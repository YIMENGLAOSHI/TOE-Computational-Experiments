"""Emit the official receipt index for one experiment, derived only from what is on disk.

Answers "these are the receipts": for every cell it records the contract hash, the file hash,
the verdict, the metric-level verdicts and the frozen-threshold anchors, and it re-checks
schema + contract-hash so the index cannot vouch for something the verifier rejects.

Usage
    python ci/make_receipt_index.py --experiment E03 --out-md reports/E03_receipts.md \
           --out-json evidence/ledgers/E03_receipt_index.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from toe_cx.contract import RECEIPT_SCHEMA, Contract              # noqa: E402
from toe_cx.hashing import sha256_file, sha256_json               # noqa: E402
from toe_cx.schema_validator import validate                      # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


def _rel(p: Path) -> str:
    try:
        return str(p.resolve().relative_to(ROOT))
    except Exception:
        return p.name


def build(directory: Path, experiment: str) -> dict:
    items, problems = [], []
    # filenames are <contract8>_<cell_id>.json, and cell ids start with the experiment tag
    for p in sorted(directory.glob(f"*_{experiment}-*.json")):
        if p.name.endswith(".contract.json"):
            continue
        receipt = json.loads(p.read_text("utf-8"))
        side = Path(str(p) + ".contract.json")
        cell_id = p.name.split("_", 1)[1][:-5] if "_" in p.name else p.stem
        if not side.exists():
            problems.append({"cell": cell_id, "why": "missing contract sidecar"})
            continue
        contract = json.loads(side.read_text("utf-8"))
        errs = (validate(receipt, RECEIPT_SCHEMA)
                 + validate(contract, json.loads(
                       (ROOT / "schemas" / "experiment_contract.schema.json").read_text("utf-8"))))
        # same stable hash the receipts store: wall-clock stamps inside the contract are
        # excluded, otherwise a re-emission would look like a tampered contract.
        if Contract(data=contract).sha256() != receipt.get("contract_sha256"):
            errs.append("contract hash mismatch")
        if errs:
            problems.append({"cell": cell_id, "why": "invalid", "errors": errs[:4]})
            continue
        items.append({
            "cell_id": cell_id,
            "receipt": p.name,
            "receipt_sha256": sha256_file(p),
            "contract_sha256": receipt["contract_sha256"],
            "experiment_id": contract["identity"]["experiment_id"],
            "prereg_sha256": contract["prediction_freeze"]["preregistration_sha256"],
            "family": receipt["inputs"].get("graph_family"),
            "params": receipt["inputs"].get("params", {}),
            "seeds": receipt["inputs"].get("n_seeds_actual"),
            "runtime_ms": receipt.get("runtime_ms"),
            "verdict": receipt["verdict"]["state"],
            "classification": receipt["verdict"]["claim_classification"],
            "grade_allowed": receipt["verdict"]["grade_allowed"],
            "reasons": receipt["verdict"]["reasons"],
            "metrics": {m["metric_name"]: m["verdict"] for m in receipt["metrics"]},
            "metric_values": {m["metric_name"]: m.get("value") for m in receipt["metrics"]},
        })
    verdicts: dict[str, int] = {}
    for it in items:
        verdicts[it["verdict"]] = verdicts.get(it["verdict"], 0) + 1
    return {"experiment": experiment,
            # repo-relative: an absolute sandbox path would leak a session id into a public repo
            "generated_from": _rel(directory),
            "n_receipts": len(items), "verdict_tally": verdicts,
            "problems": problems, "receipts": items}


def to_md(idx: dict) -> str:
    L = [f"# {idx['experiment']} 正式回执索引", "",
         f"- 来源目录：`{idx['generated_from']}`（索引只由磁盘上的回执推导，不重跑实验）",
         f"- 回执数：**{idx['n_receipts']}** · 裁决分布：`{idx['verdict_tally']}`",
         f"- 契约 SHA-256（同批）：`{idx['receipts'][0]['contract_sha256'] if idx['receipts'] else 'n/a'}`",
         f"- 预注册 SHA-256（同批）：`{idx['receipts'][0]['prereg_sha256'] if idx['receipts'] else 'n/a'}`",
         "- 逐条 schema + 契约哈希已在此过程中复核；任何不合格项都会列入 problems 而不是被略过。", ""]
    if idx["problems"]:
        L += ["## 不合格项", "", "```json", json.dumps(idx["problems"], ensure_ascii=False, indent=1), "```", ""]
    L += ["## 单元格索引", "",
          "| cell | family | 参数 | seeds | verdict | 关键度量（判定=值） | 回执 sha256(12) |",
          "|---|---|---|---|---|---|---|"]
    for it in idx["receipts"]:
        pv = it["params"]
        prm = ", ".join(f"{k}={v}" for k, v in pv.items() if k in
                         ("T", "rho", "n_nodes", "buckets", "m_primary", "level", "n"))
        mv = ", ".join(f"{k}={it['metric_values'].get(k)}"
                        for k in ("v_plus", "v_minus", "anisotropy", "cone_slack",
                                   "violation_rate", "upstream_leak") if k in it["metric_values"])
        L.append(f"| `{it['cell_id']}` | {it['family']} | {prm or '-'} | {it['seeds']} | "
                 f"**{it['verdict']}** | {mv or '-'} | `{it['receipt_sha256'][:12]}` |")
    L += ["", "## 裁决理由（逐格）", ""]
    for it in idx["receipts"]:
        L.append(f"- `{it['cell_id']}` → {it['verdict']} / {it['classification']} · "
                  f"等级上限 {it['grade_allowed']}")
        for r in it["reasons"]:
            L.append(f"  - {r}")
    L += ["", "## 可复核性", "",
          "```bash",
          "python ci/verify_receipts.py --dir evidence/receipts   # 契约哈希 + 预注册哈希 + schema",
          f"python ci/make_receipt_index.py --experiment {idx['experiment']} \\",
          "       --out-md reports/" + idx["experiment"] + "_receipts.md \\",
          "       --out-json evidence/ledgers/" + idx["experiment"] + "_receipt_index.json",
          "```", ""]
    return "\n".join(L) + "\n"


def archive_stale(directory: Path, keep_prefix: str, experiment: str) -> list[str]:
    """One official generation per code identity. Receipts emitted under an older contract
    prefix are moved to superseded/ (append-only: never deleted) so the index describes a
    single, internally consistent generation."""
    moved = []
    sup = directory / "superseded"
    sup.mkdir(exist_ok=True)
    for p in sorted(directory.glob(f"*_{experiment}-*.json")):
        # scoped to THIS experiment: a shared prefix sweep would archive sibling experiments'
        # current generation, whose contract prefix necessarily differs.
        prefix = p.name.split("_", 1)[0]
        if prefix == keep_prefix or "_" not in p.name:
            continue
        target = sup / p.name
        p.replace(target)
        moved.append(p.name)
    return moved


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--experiment", default="E03")
    ap.add_argument("--dir", default="evidence/receipts")
    ap.add_argument("--out-md", default=None)
    ap.add_argument("--out-json", default=None)
    ap.add_argument("--allow-empty", action="store_true",
                     help="a registered protocol whose matrix has not been executed yet has zero "
                          "receipts; that is a legitimate state and must be distinguishable from a "
                          "broken scan")
    ap.add_argument("--keep-prefix", default=None,
                     help="move receipts of other contract generations to superseded/")
    a = ap.parse_args(argv)
    if a.keep_prefix:
        moved = archive_stale(ROOT / a.dir, a.keep_prefix, a.experiment)
        if moved:
            print(f"archived {len(moved)} stale receipt files into {a.dir}/superseded/")
    idx = build(ROOT / a.dir, a.experiment)
    if a.out_json:
        Path(a.out_json).parent.mkdir(parents=True, exist_ok=True)
        Path(a.out_json).write_text(json.dumps(idx, ensure_ascii=False, indent=1,
                                                sort_keys=True) + "\n", "utf-8")
    if a.out_md:
        Path(a.out_md).parent.mkdir(parents=True, exist_ok=True)
        Path(a.out_md).write_text(to_md(idx), "utf-8")
    print(f"{a.experiment}: {idx['n_receipts']} receipts, tally={idx['verdict_tally']}, "
          f"problems={len(idx['problems'])}")
    return 0 if (idx["n_receipts"] or a.allow_empty) and not idx["problems"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
