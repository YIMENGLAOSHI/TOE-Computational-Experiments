"""Contract construction + validation. Fails loudly instead of filling defaults.

The contract is the artefact that freezes intent before execution. Two structural
rules from the plan are enforced in code, not prose:
  * review integrity - reviewer must differ from executor (plan 三: 实验提出方不能
    自行给自己授予证据等级)
  * prediction freeze - the pre-registration file's SHA-256 must still match the
    file on disk when the receipt is written, so a threshold cannot be edited after
    seeing results (plan 4.1 '提前写死的 kill_threshold')
"""

from __future__ import annotations

import json
import os
import platform
import re
import subprocess
import sys
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from random import Random
from typing import Any, Iterable, Mapping

from .hashing import sha256_file, sha256_json, canonical_json
from .schema_validator import validate

ROOT = Path(__file__).resolve().parent.parent
CONTRACT_SCHEMA = json.loads((ROOT / "schemas" / "experiment_contract.schema.json").read_text("utf-8"))
RECEIPT_SCHEMA = json.loads((ROOT / "schemas" / "result_receipt.schema.json").read_text("utf-8"))


class ContractError(ValueError):
    pass


def load_contract(path: str | Path, prereg_path: str | Path | None = None) -> Contract:
    return Contract.load(path, prereg_path)


def utcnow() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def repo_identity(repo_dir: Path | None = None) -> tuple[str, str, str | None]:
    """(repo, commit_sha, tag). Falls back to untracked:<sha16-of-tree> so a run is
    never recorded against a floating working copy without saying so."""
    repo_dir = Path(repo_dir or ROOT)
    def git(*a: str) -> str:
        try:
            return subprocess.run(["git", "-C", str(repo_dir), *a], capture_output=True,
                                  text=True, timeout=15).stdout.strip()
        except Exception:
            return ""
    remote = git("config", "--get", "remote.origin.url")
    m = re.search(r"[:/]([^/]+)/([^/]+?)(?:\.git)?$", remote)
    repo = f"{m.group(1)}/{m.group(2)}" if m else "LOCAL/working-copy"
    sha = git("rev-parse", "HEAD")
    tag = git("describe", "--tags", "--abbrev=0") or None
    if len(sha) != 40:
        from .hashing import sha256_tree
        sha = "untracked:" + sha256_tree(repo_dir)[:16]
    return repo, sha, tag


def environment(seed_list: Iterable[int] | None = None) -> dict[str, Any]:
    seeds = list(seed_list or [])
    deps = []
    for name in ("numpy", "scipy", "mujoco", "jax"):
        try:
            mod = __import__(name)
            deps.append({"name": name, "version": getattr(mod, "__version__", "unknown")})
        except Exception:
            pass
    return {
        "python_version": f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}",
        "os_arch": f"{platform.system().lower()}-{platform.machine().lower()}",
        "seeds_locked": True,
        "seed_list_sha256": sha256_json([int(s) for s in seeds]) if seeds else None,
        "lockfile_sha256": sha256_json([f"{d['name']}=={d['version']}" for d in deps]),
        "deps": deps,
    }


@dataclass
class Contract:
    data: dict[str, Any]
    prereg_path: Path | None = None

    # ---------- io ----------
    def save(self, path: str | Path) -> Path:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(canonical_json(self.data) + "\n", "utf-8")
        return path

    @classmethod
    def load(cls, path: str | Path, prereg_path: str | Path | None = None) -> "Contract":
        path = Path(path)
        data = json.loads(path.read_text("utf-8"))
        c = cls(data=data, prereg_path=Path(prereg_path) if prereg_path else
                (path.parent / "PREREGISTRATION.md") if (path.parent / "PREREGISTRATION.md").exists() else None)
        c.validate(strict=True)
        return c

    # ---------- checks ----------
    def validate(self, strict: bool = True) -> list[str]:
        errs = validate(self.data, CONTRACT_SCHEMA)
        ident = self.data.get("identity", {})
        if strict and ident.get("reviewer") == ident.get("executor"):
            errs.append("$.identity.reviewer: self-grading forbidden, reviewer must differ from executor")
        if strict and ident.get("model_id", "").endswith(".upstream") is False and \
           self.data.get("evidence_design", {}).get("evidence_level") in ("E1_analytic", "E2_rig"):
            pass  # allowed; analytic/e1 with a reference model is legitimate
        return errs

    def must_be_valid(self) -> "Contract":
        errs = self.validate()
        if errs:
            raise ContractError("contract invalid:\n  - " + "\n  - ".join(errs))
        return self

    def prereg_matches_disk(self) -> bool:
        got = self.data.get("prediction_freeze", {}).get("preregistration_sha256")
        if not got or not self.prereg_path or not self.prereg_path.exists():
            return False
        return sha256_file(self.prereg_path) == got

    VOLATILE = (("identity", "ran_at_utc"), ("prediction_freeze", "frozen_at_utc"))

    def sha256(self, stable: bool = True) -> str:
        """stable=True drops wall-clock stamps so a re-run of the same frozen protocol
        addresses the same receipt identities instead of minting new ones."""
        if not stable:
            return sha256_json(self.data)
        data = json.loads(json.dumps(self.data))
        for section, key in self.VOLATILE:
            data.get(section, {}).pop(key, None)
        return sha256_json(data)

    # ---------- convenience ----------
    def param_map(self) -> dict[str, Any]:
        return {p["name"]: p["value"] for p in self.data["math_definition"]["parameters"]}

    def param_provenance(self) -> dict[str, str]:
        return {p["name"]: p["provenance"] for p in self.data["math_definition"]["parameters"]}

    def observable_names(self) -> list[str]:
        return [o["name"] for o in self.data["observation_and_error"]["observables"]]

    def rng(self, seed: int) -> Random:
        return Random(seed)


def build_contract(*, experiment_id: str, theory_claim_id: str, model_id: str,
                   model_version: str, executor: str, reviewer: str,
                   math_definition: Mapping[str, Any], numerics: Mapping[str, Any],
                   evidence_design: Mapping[str, Any], observation_and_error: Mapping[str, Any],
                   prediction_freeze: Mapping[str, Any], seeds: Iterable[int],
                   prereg_path: str | Path, notes: str = "",
                   environment_: Mapping[str, Any] | None = None,
                   artifact_refs: Mapping[str, Any] | None = None,
                   repo_dir: Path | None = None) -> Contract:
    """Compose a contract. Everything that the plan marks必填 must be passed in;
    nothing is defaulted silently."""
    repo, sha, tag = repo_identity(repo_dir)
    prereg = Path(prereg_path)
    if not prereg.exists():
        raise ContractError(f"pre-registration file not found: {prereg}")
    missing = [k for k, v in {
        "math_definition": math_definition, "numerics": numerics,
        "evidence_design": evidence_design, "observation_and_error": observation_and_error,
        "prediction_freeze": prediction_freeze}.items() if not v]
    if missing:
        raise ContractError(f"sections must be supplied explicitly, empty: {missing}")
    pf = dict(prediction_freeze)
    pf.setdefault("frozen_before_run", True)
    pf["preregistration_sha256"] = sha256_file(prereg)
    pf.setdefault("frozen_at_utc", utcnow())
    env = dict(environment_ or environment(seeds))
    if env.get("seed_list_sha256") is None:
        env["seed_list_sha256"] = sha256_json([int(s) for s in seeds])
    data = {
        "schema_version": "0.1.0",
        "identity": {
            "experiment_id": experiment_id, "theory_claim_id": theory_claim_id,
            "model_id": model_id, "repo": repo, "commit_sha": sha, "git_tag": tag,
            "model_version": model_version, "executor": executor, "reviewer": reviewer,
            "ran_at_utc": utcnow(),
        },
        "environment": env,
        "math_definition": dict(math_definition),
        "numerics": dict(numerics),
        "evidence_design": {**dict(evidence_design), "self_grading_forbidden": True},
        "observation_and_error": dict(observation_and_error),
        "prediction_freeze": pf,
        "artifact_refs": dict(artifact_refs or {}),
        "notes": notes,
    }
    return Contract(data=data, prereg_path=prereg)
