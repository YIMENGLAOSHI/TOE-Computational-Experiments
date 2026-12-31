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

from . import cdsi, cavewire, garden_simulator, hoptether
from .cdsi import BarNetReference as CDSIBarNetReference, cdsi_provenance, run_l1_fixture
from .hoptether import HoptetherTetherReference, hoptether_provenance
from .cavewire import CavewireTetherReference, cavewire_provenance
from .garden_simulator import GardenSimulatorGraph, GovernanceIsNotPhysics

__all__ = ["CDSIBarNetReference", "cdsi_provenance", "HoptetherTetherReference",
           "hoptether_provenance", "CavewireTetherReference", "cavewire_provenance",
           "GardenSimulatorGraph", "GovernanceIsNotPhysics"]

#: Pinned upstream revisions this adapter layer was written against.
#: T1: 这里的值来自各适配器模块常量（单一事实源），不再手写日期标签——
#: 手写会与适配器里的 pin 各自漂移，而 `main@日期` 本身不是不可变身份。
PINNED = {
    "CDSI": {
        "repo": cdsi.UPSTREAM_REPO, "commit": cdsi.UPSTREAM_COMMIT,
        "commit_date": cdsi.UPSTREAM_COMMIT_DATE, "files": dict(cdsi.UPSTREAM_FILE_BLOBS),
    },
    "hoptether": {
        "repo": hoptether.UPSTREAM_REPO, "commit": hoptether.UPSTREAM_COMMIT,
        "commit_date": hoptether.UPSTREAM_COMMIT_DATE, "files": dict(hoptether.UPSTREAM_FILE_BLOBS),
    },
    "cavewire": {
        "repo": cavewire.UPSTREAM_REPO, "commit": cavewire.UPSTREAM_COMMIT,
        "commit_date": cavewire.UPSTREAM_COMMIT_DATE, "files": dict(cavewire.UPSTREAM_FILE_BLOBS),
    },
    "garden-simulator": {
        "repo": garden_simulator.UPSTREAM_REPO, "commit": garden_simulator.UPSTREAM_COMMIT,
        "commit_date": garden_simulator.UPSTREAM_COMMIT_DATE,
        "files": dict(garden_simulator.UPSTREAM_FILE_BLOBS),
    },
}

__all__ = list(__all__) + ["PINNED"]
