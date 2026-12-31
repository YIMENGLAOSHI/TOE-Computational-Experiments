"""Export the sampled distance traces E15's figures need (small, reviewable, regenerable)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import run_e15 as E  # noqa: E402

OUT = Path(__file__).resolve().parents[2] / "evidence" / "ledgers" / "E15_series.json"
STRIDE = 32


def sample(net, T, m, nodes, x_star):
    xf, ser, _ = E.integrate(net, T, m=m, track=nodes)
    out = {}
    for v in nodes:
        s = ser[v]
        peak = max(s) or 1.0
        out[str(v)] = {"t": [round(i / m, 6) for i in range(0, len(s), STRIDE)],
                       "x": [round(s[i], 9) for i in range(0, len(s), STRIDE)],
                       "dist": [round((x_star[v] - s[i]) / x_star[v], 9)
                                for i in range(0, len(s), STRIDE)],
                       "final": round(xf[v], 12), "x_star": round(x_star[v], 12)}
    return out


def main():
    pred = E.predict()
    out = {"stride": STRIDE, "m": E.M}
    for tag, (net, T, nodes) in {
        "MERGE_SLOW": (E.merge_net(E.WM_S, E.LM_S), 48, [12]),
        "MERGE_FAST": (E.merge_net(E.WM_F, E.LM_F), 32, [12]),
        "LOOP": (E.loop_net(True), 64, [2, 3, 4]),
    }.items():
        xs = pred["slow"]["x_star"] if tag == "MERGE_SLOW" else (
            pred["fast"]["x_star"] if tag == "MERGE_FAST" else pred["loop"]["x_loop"])
        out[tag] = sample(net, T, E.M, nodes, xs)
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print("wrote", OUT, OUT.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
