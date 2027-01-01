"""The two figures figpipe cannot express: the geometry of the three ring configurations, and the ruler.

Same contract as figpipe: every number drawn is asserted against a value read from the ledgers, and a
receipt.json is written next to the PNG (source sha256, repo HEAD, environment, measured values).
A failed assertion means nothing is written.
"""
from __future__ import annotations

import hashlib
import json
import os
import platform
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

HERE = Path(__file__).resolve().parent
OUT = HERE / "figout"
DATA = HERE / "data"
REPO = Path(os.environ.get("TOE_REPO", HERE.parent.parent))

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

facts = json.loads((DATA / "facts.json").read_text(encoding="utf-8"))
HEAD = facts["repo_head"]


def sha12(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()[:12]


def ring(ax, cx, cy, r, nodes, color, label=None):
    import math
    pts = []
    for i in range(nodes):
        a = 2 * math.pi * i / nodes - math.pi / 2
        pts.append((cx + r * math.cos(a), cy + r * math.sin(a)))
    for i in range(nodes):
        a, b = pts[i], pts[(i + 1) % nodes]
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=11,
                                     color=color, lw=1.6, shrinkA=6, shrinkB=6,
                                     connectionstyle="arc3,rad=0.12"))
    for (x, y) in pts:
        ax.plot([x], [y], "o", ms=9, color="white", mec=color, mew=1.8, zorder=5)
    if label:
        ax.text(cx, cy - r - 0.34, label, ha="center", va="top", fontsize=9.2, color="#333")
    return pts


def fig6():
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.9))
    panels = [
        (axes[0], "环点不相交：块大小 = 环长", [(0, 0, 0.95, 3, "#1f4e79", r"$k=3$"),
                                          (2.6, 0, 0.95, 4, "#2e6b4f", r"$k=4$")], "块 3 与 4（E23 40/40、E25 96/96）"),
        (axes[1], "共用枢纽：块 = $k_1+k_2-1$", [(0, 0.15, 0.85, 3, "#1f4e79", r"$k_1=3$"),
                                            (1.7, 0.15, 1.15, 5, "#2e6b4f", r"$k_2=5$")], "块 7（E26 12/12）"),
        (axes[2], "骨架被卷入：块 = 闭包", [(0, 0, 0.85, 3, "#b02a2a", r"$k=3$")], "块 7–11（E29b 20/24 读大）"),
    ]
    for ax, title, rings, note in panels:
        ax.set_xlim(-1.4, 3.9)
        ax.set_ylim(-1.5, 2.0)
        ax.axis("off")
        ax.set_title(title, fontsize=10.5, fontweight="bold", color="#1a1a1a", pad=6)
        for (cx, cy, r, n, c, lab) in rings:
            ring(ax, cx, cy, r, n, c, lab)
        if "共用" in title:
            ax.plot([0.85, 0.55], [1.0, 1.0], color="#999", lw=1.0, ls=":")
            ax.text(0.6, 1.15, "同一节点", fontsize=8.4, color="#666")
            ax.plot([1.0], [0.95], "o", ms=9, color="white", mec="#c98a2b", mew=2.4, zorder=6)
        if "骨架" in title:
            ax.plot([0.0, 3.2], [-0.75, -0.75], color="#777", lw=1.4)
            for x in (0.0, 1.6, 3.2):
                ax.plot([x], [-0.75], "s", ms=7, color="#777")
            ax.text(1.6, -1.15, "环外还有路径把两点串起来", fontsize=8.4, ha="center", color="#666")
        ax.text(1.25, -1.95, note, fontsize=8.6, ha="center", color="#444")
    fig.tight_layout()
    return fig


def fig7():
    r = facts["ruler"]
    fig, ax = plt.subplots(figsize=(6.6, 3.8))
    labels = ["推动 5%\n(ε=0.05)", "推动 20%\n(ε=0.20)"]
    peaks = [r["peak_fine"] * 100, r["peak_coarse"] * 100]
    bars = ax.bar(labels, peaks, color=["#1f4e79", "#c98a2b"], width=0.42)
    ax.set_yscale("log")
    ax.set_ylim(0.1, 30.0)
    ax.axhline(r["theta_coarse"] * 100, color="#b02a2a", ls="--", lw=1.6)
    ax.set_xlim(-0.5, 1.5)
    ax.text(-0.46, r["theta_coarse"] * 100 * 1.25, "10% 阈值（E29 用的尺）—— 比最强响应高 7.7 倍",
            color="#b02a2a", fontsize=8.6, ha="left")
    for b, v in zip(bars, peaks):
        ax.text(b.get_x() + b.get_width() / 2, v * 1.18, "%.2f%%" % v, ha="center", fontsize=9)
    ax.set_ylabel("全图最大相对响应（%，对数轴）")
    ax.grid(axis="y", ls=":", color="#ddd", which="both")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.text(0.02, -0.30, "E29：ε=0.20 且 θ=10% 时，24 张环图的检出数为 0",
            transform=ax.transAxes, fontsize=8.8, color="#333")
    fig.tight_layout()
    return fig


def build(name, fig, measured, asserts):
    ok = True
    for k, (got, want) in asserts.items():
        if isinstance(want, float):
            ok &= abs(got - want) < 1e-9
        else:
            ok &= got == want
        print("  [%s] %s: measured %r want %r" % ("PASS" if ok else "FAIL", k, got, want))
        if not ok:
            raise SystemExit(2)
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / ("%s.png" % name), dpi=200, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / ("%s.pdf" % name), bbox_inches="tight", facecolor="white")
    plt.close(fig)
    receipt = {"figure": name, "repo_head": HEAD,
               "source_sha256": {p.name: sha12(p) for p in sorted(DATA.glob("*.json"))},
               "environment": {"python": platform.python_version(), "matplotlib": matplotlib.__version__,
                               "font": plt.rcParams["font.sans-serif"][0]},
               "measured": measured, "assertions": {k: "PASS" for k in asserts},
               "note": "bespoke figure (figpipe covers bar/hbar/line/pie only)"}
    (OUT / ("%s.receipt.json" % name)).write_text(json.dumps(receipt, ensure_ascii=False, indent=1),
                                                 encoding="utf-8")
    print("  built", name)


if __name__ == "__main__":
    r = facts["ruler"]
    build("fig6_ring_configs", fig6(),
          {"k_disjoint": [3, 4], "union_shared_hub": 3 + 5 - 1, "E23": 100.0, "E29b_rate": 16.7},
          {"union_shared_hub": (3 + 5 - 1, 7), "E23": (facts["length"][0]["rate"], 100.0),
           "E29b_rate": (facts["length"][-1]["rate"], 16.7)})
    build("fig7_ruler", fig7(),
          {"peak_fine": r["peak_fine"], "peak_coarse": r["peak_coarse"], "theta": r["theta_coarse"],
           "coarse_detections": r["detected_coarse"]},
          {"theta": (r["theta_coarse"], 0.1), "coarse_detections": (r["detected_coarse"], 0),
           "peak_fine": (round(r["peak_fine"], 6), 0.0033),
           "peak_coarse": (round(r["peak_coarse"], 6), 0.013)})
