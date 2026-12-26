"""Offline re-verification of committed receipts against their contract sidecars.

Proves three things without running any experiment: the receipt matches the JSON schema, the
contract still matches the pre-registration file it was frozen against, and the receipt's
`contract_sha256` really is the hash of the sidecar contract. A receipt that cannot be
re-derived is a rumor, not evidence.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from toe_cx.contract import CONTRACT_SCHEMA, RECEIPT_SCHEMA, Contract   # noqa: E402
from toe_cx.hashing import sha256_json                            # noqa: E402
from toe_cx.schema_validator import validate                      # noqa: E402

#: One pre-registration per experiment; a receipt is checked against the file whose hash it
#: carries (globbed, so adding E03.. does not need edits here).
PREREG_GLOB = "experiments/*/PREREGISTRATION.md"


def verify(directory: Path) -> dict:
    bad, ok = [], 0
    from toe_cx.hashing import sha256_file
    for p in sorted(directory.glob("*.json")):
        if p.name.endswith(".contract.json"):
            continue
        receipt = json.loads(p.read_text("utf-8"))
        side = Path(str(p) + ".contract.json")
        if not side.exists():
            bad.append({"receipt": p.name, "why": "missing contract sidecar"})
            continue
        contract = json.loads(side.read_text("utf-8"))
        errs = validate(receipt, RECEIPT_SCHEMA) + validate(contract, CONTRACT_SCHEMA)
        if errs:
            bad.append({"receipt": p.name, "why": "schema", "errors": errs[:5]})
            continue
        if Contract(data=contract).sha256() != receipt.get("contract_sha256"):
            bad.append({"receipt": p.name, "why": "contract_sha256 does not match the sidecar"})
            continue
        want = contract.get("prediction_freeze", {}).get("preregistration_sha256")
        files = [Path(f) for f in Path(__file__).resolve().parents[1].glob(PREREG_GLOB)]
        if want and not any(sha256_file(f) == want for f in files):
            bad.append({"receipt": p.name,
                        "why": "no PREREGISTRATION.md matches the frozen hash "
                               "(changed or untracked after these receipts were frozen)"})
            continue
        ok += 1
    return {"verified": ok, "failed": bad, "dir": str(directory)}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="evidence/receipts")
    a = ap.parse_args(argv)
    rep = verify(Path(a.dir) if Path(a.dir).is_absolute()
                 else Path(__file__).resolve().parents[1] / a.dir)
    print(json.dumps(rep, ensure_ascii=False, indent=1))
    return 0 if rep["verified"] and not rep["failed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
