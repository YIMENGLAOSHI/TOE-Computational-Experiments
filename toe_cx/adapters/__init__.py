"""Versioned upstream adapters (plan 三: "由版本化 adapter 调用；避免复制后公式漂移").

Rules the adapters enforce in code:
  * each adapter states the upstream repo, the pinned commit it was written against and
    whether the code path in use is the upstream import or a local reference
    reimplementation ("provenance" in every returned payload);
  * a reference reimplementation gets a *distinct* model_id suffix (.reference) so a
    receipt can never be read as an upstream run;
  * garden-simulator is a governance graph and is refused as a PhysicsModel, by name.
"""

from __future__ import annotations

from .cdsi import BarNetReference as CDSIBarNetReference, cdsi_provenance, run_l1_fixture
from .hoptether import HoptetherTetherReference, hoptether_provenance
from .cavewire import CavewireTetherReference, cavewire_provenance
from .garden_simulator import GardenSimulatorGraph, GovernanceIsNotPhysics

__all__ = ["CDSIBarNetReference", "cdsi_provenance", "HoptetherTetherReference",
           "hoptether_provenance", "CavewireTetherReference", "cavewire_provenance",
           "GardenSimulatorGraph", "GovernanceIsNotPhysics"]

#: Pinned upstream revisions this adapter layer was written against (plan P0: commit 固定快照).
PINNED = {
    "CDSI": "main@2026-12-25 (cdsi/mechanics.py, cdsi/geometry.py, docs/M1_SYMBOL_CONTRACT.md)",
    "hoptether": "main@2026-12-25 (sim/tether_sim.py)",
    "cavewire": "main@2026-12-25 (tools/tether_physics.py)",
    "garden-simulator": "main@2026-12-24 (engine/sim_engine.py)",
}
