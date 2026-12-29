#!/usr/bin/env python3
"""Measure what the ring actually bought: one layer at m = 128 / 512 / 1024, peak RSS included.

This is a *probe*, not a protocol: it runs one layer of the committed lattice on the committed
device-drive parameters and measures time and resident memory. It exists because the price of deciding
L was, until now, quoted from a single linear extrapolation over m (a mistake already recorded twice in
reports/PROGRAM_STATUS.md). Peak RSS is sampled from /proc/self/status every second on a thread, so a
transient spike during the per-row copy is not missed.

Writes evidence/ledgers/hist_ring_memory.json. Numbers in the documents must be copied from there, never
typed from a previous session's memory.
"""

from __future__ import annotations

import argparse
import json
import random
import sys
import threading
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
for _p in (ROOT,) + tuple(ROOT / "experiments" / d for d in
                          ("E03", "E03b", "E03d", "E03e", "E08", "E09", "E09b", "E09c", "E09d", "E09e")):
    sys.path.insert(0, str(_p))

import run_e09 as E09                                          # noqa: E402
import run_e09e as E09E                                        # noqa: E402
import toe_cx.causal_model as CM                               # noqa: E402
from toe_cx.contract import utcnow                             # noqa: E402

LEDGER = ROOT / "evidence" / "ledgers" / "hist_ring_memory.json"


def rss_mb() -> float:
    with open("/proc/self/status", encoding="utf-8") as f:
        for line in f:
            if line.startswith("VmRSS:"):
                return int(line.split()[1]) / 1024.0
    raise RuntimeError("VmRSS not found")


def probe(m: int) -> dict:
    g = E09.E3D.build(E09E.T, seed=E09.E3.SEED_BASE)
    src, _ = E09.E3D.choose_source(g, E09E.T + 2)
    t_end = E09E.T + 2
    prm = dict(E09.E3.PARAMS, family="lattice_open_d2", n=g.n, seed=E09.E3.SEED_BASE, m_substeps=m,
               rho=E09.RHO, rho_axis=0.0, variant="reference", t_end=t_end,
               front_window=[E09.E3E.WINDOW_LO * t_end, E09.E3E.WINDOW_HI * t_end], front_steps=24,
               cone_slack_tol=2.0 / m, anisotropy=True, measure_axes=[0, 1],
               source=(src if src >= 0 else None), linear=False)
    mod = CM.LocalCausalDAG(g)
    peak, stop = [0.0], [False]

    def sample():
        while not stop[0]:
            peak[0] = max(peak[0], rss_mb())
            time.sleep(1.0)

    th = threading.Thread(target=sample, daemon=True)
    th.start()
    base = rss_mb()
    st = mod.initialize(prm, None, random.Random(0))
    t0 = time.perf_counter()
    st = mod.step(st, 1.0)
    secs = time.perf_counter() - t0
    stop[0] = True
    th.join(timeout=2)
    row = st.hist[-1]
    return {"m": m, "n": g.n, "seconds_one_layer": round(secs, 1),
            "peak_rss_mb": round(peak[0], 0), "rss_after_initialise_mb": round(base, 0),
            "hist_rows": len(st.hist), "row_typecode": getattr(row, "typecode", "list"),
            "bytes_per_row": len(row.tobytes()) if hasattr(row, "tobytes") else None,
            "projected_27_layers_minutes": round(secs * 27 / 60.0, 1)}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--m", type=int, action="append", default=None,
                    help="repeatable; defaults to 128 512 1024")
    a = ap.parse_args(argv)
    ms = a.m or [128, 512, 1024]
    led = json.loads(LEDGER.read_text("utf-8")) if LEDGER.exists() else {"schema": "hist_ring_memory/1"}
    for m in ms:
        r = probe(m)
        led[f"m{m}"] = {**r, "generated_at_utc": utcnow()}
        LEDGER.write_text(json.dumps(led, ensure_ascii=False, indent=1, sort_keys=True) + "\n", "utf-8")
        print(f"m={m}: {r['seconds_one_layer']}s/layer, peak {r['peak_rss_mb']:.0f} MB, "
              f"{r['bytes_per_row']} B/row, {r['hist_rows']} rows, "
              f"projected 27 layers {r['projected_27_layers_minutes']} min", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
