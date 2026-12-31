"""garden-simulator adapter - governance graph only, physically inert by construction.

Plan 2.2 / 三 is unambiguous: garden-simulator propagates rules over a repo dependency graph
(edge kinds prereq/data/acceptance/sink/schema/audit), its blocking predictions were falsified
by real subsequent-commit data (RMSE 0.658-0.707 vs a prevalence baseline of 0.516), and it must
stay out of any PhysicsModel rhs. This adapter therefore:

  * exposes structural analysis (blocked sets, leverage, budget counterfactuals);
  * refuses to satisfy the PhysicsModel interface (GovernanceIsNotPhysics);
  * carries the falsified-history record so the negative result stays attached to the tool.
"""

from __future__ import annotations

import math

UPSTREAM_REPO = "YIMENGLAOSHI/garden-simulator"
UPSTREAM_FILE = "engine/sim_engine.py"
# T1: 上游引用必须是**不可变 commit SHA**。此前为 `main@日期` 标签——同名分支会继续前进，
# 于是"已固定快照"只是措辞：同一份适配器声明会随上游新提交指向不同代码，
# 历史实验无法长期复现。日期保留为注释性元数据，不再充当身份。
UPSTREAM_COMMIT = "ecb3d8617f7636a27e2d5de3fcf9d78f5e433fd3"
UPSTREAM_COMMIT_DATE = "2026-12-24T23:55:16Z"
UPSTREAM_FILE_BLOBS = {
    "engine/sim_engine.py": "9f79e5989e05f05ce86d15dee53bc929883377ba"
}
UPSTREAM_PIN = UPSTREAM_COMMIT
EDGE_KINDS = ("prereq", "data", "acceptance", "sink", "schema", "audit")

#: the negative result that must travel with this tool (plan 2.2, plan 4.4)
FALSIFICATION_RECORD = {
    "claim": "the simulated blocking / leverage ranking predicts which repositories are stuck",
    "test": "garden-sim2real/experiments/2026-12-25-blocking-semantics (prereg b4a21c1)",
    "observed": {"rmse_three_blocking_semantics": [0.658, 0.707],
                  "prevalence_baseline_rmse": 0.516,
                  "beats_random_label_permutation": False,
                  "downstream_commits_observed": "仓在被判上游卡死后的窗口内仍有实质提交"},
    "verdict": "rejected for scheduling use",
    "status": "retained as the ecosystem's standard falsification exemplar",
}


class GovernanceIsNotPhysics(TypeError):
    pass


class GardenSimulatorGraph:
    """Read-only structural analysis over a project DAG."""

    model_id = "garden_simulator.governance_graph"
    provenance = "reference_reimplementation"

    def __init__(self, nodes: list[dict], edges: list[dict]):
        self.nodes = {n["id"]: n for n in nodes}
        self.edges = [e for e in edges if e.get("kind") in EDGE_KINDS]
        self._out, self._inn = self._adjacency()
        for e in edges:
            if e.get("kind") not in EDGE_KINDS:
                raise ValueError(f"unknown edge kind {e.get('kind')!r}; allowed {EDGE_KINDS}")

    def _adjacency(self):
        out = {k: [] for k in self.nodes}
        inn = {k: [] for k in self.nodes}
        for e in self.edges:
            out[e["from"]].append(e)
            inn[e["to"]].append(e)
        return out, inn

    # ------------------------------------------------------------------ structure
    def blocked_nodes(self) -> set[str]:
        return {k for k, n in self.nodes.items() if n.get("state") == "blocked"}

    def effectively_blocked(self, mode: str = "any") -> set[str]:
        """Transitive closure of blocking along prereq/acceptance edges, as upstream defines it."""
        strict = ("prereq", "acceptance")
        seen, frontier = set(), self.blocked_nodes()
        while frontier:
            nxt = set()
            for u in frontier:
                for e in self._out[u]:
                    if e["kind"] not in strict and mode == "any":
                        continue
                    v = e["to"]
                    if v in seen:
                        continue
                    deps = [x["from"] for x in self._inn[v] if x["kind"] in strict]
                    if mode == "any" and any(d in seen | self.blocked_nodes() for d in deps):
                        seen.add(v)
                        nxt.add(v)
                    elif mode == "all" and deps and all(d in seen | self.blocked_nodes()
                                                        for d in deps):
                        seen.add(v)
                        nxt.add(v)
            frontier = nxt
        return seen

    def consumers_of(self, x: str) -> list[str]:
        return sorted({e["to"] for e in self._out[x]})

    def unsound_nodes(self) -> list[str]:
        return sorted(k for k, n in self.nodes.items()
                       if any(e["kind"] == "acceptance" and e["from"] == k for e in self._out[k])
                       and n.get("state") == "blocked")

    def leverage(self) -> dict[str, int]:
        return {k: len(self.consumers_of(k)) for k in sorted(self.nodes)}

    def simulate_budget(self, max_b: int = 4) -> dict[str, list[str]]:
        """Greedy budget counterfactual: which nodes get unblocked with b parallel workers."""
        blocked = self.effectively_blocked()
        free = [k for k in self.nodes if k not in blocked]
        plan, cur = {}, list(free)
        for b in range(1, max_b + 1):
            pick = sorted(cur)[:b]
            plan[str(b)] = pick
            cur = [k for k in cur if k not in pick]
        return plan

    # ------------------------------------------------------------------ boundaries
    def rhs(self, *a, **kw):
        raise GovernanceIsNotPhysics(
            "garden-simulator models repository dependencies, not physical dynamics. "
            "Routing it into a PhysicsModel rhs would let a project-graph rule be read as a "
            "law of nature - explicitly refused (plan 2.2 / 十).")

    def initialize(self, *a, **kw):
        raise GovernanceIsNotPhysics("no physical state: this is a governance graph")

    def summary(self) -> dict:
        return {"nodes": len(self.nodes), "edges": len(self.edges),
                "kinds": sorted({e["kind"] for e in self.edges}),
                "blocked": sorted(self.blocked_nodes()),
                "effectively_blocked": sorted(self.effectively_blocked()),
                "leverage_top": sorted(self.leverage().items(), key=lambda kv: -kv[1])[:5],
                "falsification_record": FALSIFICATION_RECORD,
                "pinned": {"repo": UPSTREAM_REPO, "file": UPSTREAM_FILE, "pin": UPSTREAM_PIN}}
