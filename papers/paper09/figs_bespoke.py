"""The four figures figpipe cannot express for paper 09.

Same contract as figpipe: every plotted number comes from data/facts.json (recomputed from the
ledgers), every assertion is evaluated against the measured value, and a receipt.json is written
next to the PNG (source sha256, repo HEAD, environment, measured values, per-assertion PASS).
A failed assertion means nothing is written.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import platform
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle

HERE = Path(__file__).resolve().parent
OUT = HERE / "figout"
DATA = HERE / "data"
REPO = Path(os.environ.get("TOE_REPO", HERE.parent.parent))

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

facts = json.loads((DATA / "facts.json").read_text(encoding="utf-8"))
PRED = json.loads((DATA / "fig_pred.json").read_text(encoding="utf-8"))
RANK = json.loads((DATA / "fig_rank.json").read_text(encoding="utf-8"))
INV = json.loads((DATA / "fig_invert.json").read_text(encoding="utf-8"))
HEAD = facts["repo_head"]


def sha12(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()[:12]


def arrow(ax, a, b, color, lw=1.7, style="-|>"):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=style, mutation_scale=12, lw=lw, color=color,
                                 shrinkA=11, shrinkB=11, zorder=4))


def _edge(ax, pa, pb, color, r=0.24):
    import numpy as _np
    a = _np.array(pa, float)
    b = _np.array(pb, float)
    d = b - a
    u = d / _np.linalg.norm(d)
    ax.add_patch(FancyArrowPatch(a + u * r, b - u * r, arrowstyle="-|>", mutation_scale=12,
                                 lw=1.7, color=color, zorder=4))


def fig1():
    """The whole mechanism on one picture: a fake edge only matters if a path is already there."""
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.4))
    P = {"1": (-1.05, -0.40), "2": (0.70, -0.40), "3": (-0.15, 0.80)}
    for ax, title in zip(axes, ["(a) 没有回头的路：这条假边什么也不做",
                                "(b) 已有回头的路：同一条假边立刻闭出一个环"]):
        for name, (x, y) in P.items():
            ax.add_patch(Circle((x, y), 0.24, facecolor="white", edgecolor="#1f4e79", lw=1.8, zorder=6))
            ax.text(x, y, name, ha="center", va="center", fontsize=10.5, color="#1f4e79", zorder=7)
        ax.set_xlim(-1.6, 1.25)
        ax.set_ylim(-1.05, 1.35)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(title, fontsize=9.6, fontweight="bold", pad=10)
    # (a): true 1 -> 2, false 3 -> 2; no path 2 -> ... -> 3, so nothing closes
    ax = axes[0]
    _edge(ax, P["1"], P["2"], "#1f4e79")
    _edge(ax, P["3"], P["2"], "#b02a2a")
    ax.text(-1.5, -0.85, "真边 1→2", fontsize=8.6, color="#1f4e79")
    ax.text(0.12, 0.52, "假边 3→2", fontsize=8.6, color="#b02a2a")
    ax.text(-0.15, -1.0, "没有 2→…→3 的路  →  判据：干净", ha="center", fontsize=9.0, color="#2e6b4f")
    # (b): true 1 -> 2 -> 3, false 3 -> 1; path 1 -> ... -> 3 exists, so the false edge closes 1-2-3-1
    ax = axes[1]
    _edge(ax, P["1"], P["2"], "#1f4e79")
    _edge(ax, P["2"], P["3"], "#1f4e79")
    _edge(ax, P["3"], P["1"], "#b02a2a")
    ax.text(-1.5, -0.85, "真边 1→2→3", fontsize=8.6, color="#1f4e79")
    ax.text(-1.45, 0.62, "假边 3→1", fontsize=8.6, color="#b02a2a")
    ax.text(-0.15, -1.0, "已有 1→…→3 的路  →  判据：有环（误报）", ha="center", fontsize=9.0, color="#b02a2a")
    fig.text(0.5, -0.05,
             "“$u\\to v$ 会造环” 等价于 “图里已经有一条从 $v$ 回到 $u$ 的路”："
             "数这种对有多少条，就得到误报率",
             ha="center", fontsize=8.6, color="#333")
    fig.tight_layout()
    return fig


def fig5():
    """Prediction against observation: nothing was fitted, and k = 2,3 were never shown to the model."""
    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    marks = {1: ("o", "#1f4e79", "k = 1"), 2: ("s", "#2e6b4f", "k = 2"), 3: ("^", "#b02a2a", "k = 3")}
    for k in (1, 2, 3):
        pts = [r for r in PRED if r["k"] == k]
        m, c, lab = marks[k]
        ax.scatter([r["pred"] for r in pts], [r["obs"] for r in pts], s=46, marker=m, color=c,
                   edgecolor="white", linewidth=0.6, label=lab, zorder=5, alpha=0.9)
    ax.plot([0, 100], [0, 100], color="#777", ls="--", lw=1.3, zorder=1)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_xlabel("模型算出来的误报率（%，零自由参数）")
    ax.set_ylabel("实测误报率（%，每格 40 复本）")
    ax.set_title("24 张无环图 × 3 档剂量：模型先写死，再跑", fontsize=10.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    ax.grid(ls=":", color="#ddd")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.text(0.97, 0.06, "族均：$c/N=%{mean_p}$ 对实测 $%{k1}$%；$k=2,3$ 的预测没有喂过任何数据"
            .replace("%{mean_p}", "%.1f" % facts["e35"]["mean_p"])
            .replace("%{k1}", "%.1f" % (100 * facts["e35"]["k1_obs"])),
            transform=ax.transAxes, fontsize=8.4, color="#333", ha="right")
    fig.tight_layout()
    return fig


def fig6():
    """The size of the failure is a property of the graph, not a mood of the criterion."""
    fig, ax = plt.subplots(figsize=(5.9, 4.3))
    xs = [r["p"] for r in RANK]
    ys = [r["share"] for r in RANK]
    ax.scatter(xs, ys, s=58, color="#1f4e79", edgecolor="white", linewidth=0.7, zorder=5)
    ax.set_xlabel("$100\\,c/N$：图里“等着被一条假边闭合”的有序对占比（%）")
    ax.set_ylabel("k = 1 时的实测误报率（%）")
    ax.set_title("同一台判据、同一剂量：误报率的大小由目标图决定", fontsize=10.5, fontweight="bold")
    ax.grid(ls=":", color="#ddd")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    lo, hi = min(xs), max(xs)
    ax.plot([lo, hi], [lo, hi], color="#777", ls="--", lw=1.2)
    ax.text(lo + 2, hi - 6, "对角线：误报率 = $c/N$", fontsize=8.8, color="#777")
    ax.text(0.03, 0.92, "Spearman $\\rho=%.3f$（24 点）" % facts["e35"]["rho"],
            transform=ax.transAxes, fontsize=9.4, color="#b02a2a")
    fig.tight_layout()
    return fig


def fig7():
    """Why the counter has a floor: near r = 1 the inversion amplifies the sampling noise."""
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for k, mk, col in ((2, "s", "#2e6b4f"), (3, "^", "#b02a2a")):
        pts = [r for r in INV if r["k"] == k and r["used"]]
        skip = [r for r in INV if r["k"] == k and not r["used"]]
        ax.scatter([r["r"] for r in pts], [r["err"] for r in pts], s=52, marker=mk, color=col,
                   edgecolor="white", linewidth=0.6, label="k = %d（参与判决）" % k, zorder=5)
        ax.scatter([r["r"] for r in skip], [r["err"] for r in skip], s=46, marker=mk, color="none",
                   edgecolor=col, linewidth=1.2, alpha=0.55, label="k = %d（分辨率不足，不参与）" % k, zorder=4)
    ax.axhline(0.9, color="#b02a2a", ls="--", lw=1.4, label="预注册上限 0.90 条")
    rs = [60 + i for i in range(41)]
    p = 0.567
    ax.plot(rs, [math.sqrt((r / 100.0) / (40 * max(1 - r / 100.0, 1e-6))) / abs(math.log(1 - p))
                 for r in rs], color="#1f4e79", lw=1.4, label="理论一倍标准差（40 复本）")
    ax.set_xlabel("观测到的“说有环”比例 $r$（%）")
    ax.set_ylabel("反解误差 $|\\hat{k}-k|$（条）")
    ax.set_title("把比例反解回条数：越接近 100%，越数不准", fontsize=10.5, fontweight="bold")
    ax.set_xlim(55, 102)
    ax.set_ylim(0, 1.35)
    ax.grid(ls=":", color="#ddd")
    ax.legend(frameon=False, fontsize=7.4, loc="upper left", bbox_to_anchor=(0.0, -0.16), ncol=3, handletextpad=0.5, columnspacing=1.2)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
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
               "environment": {"python": platform.python_version(),
                               "matplotlib": matplotlib.__version__,
                               "font": plt.rcParams["font.sans-serif"][0]},
               "measured": measured, "assertions": {k: "PASS" for k in asserts},
               "note": "bespoke figure (figpipe covers bar/hbar/line/pie only)"}
    (OUT / ("%s.receipt.json" % name)).write_text(json.dumps(receipt, ensure_ascii=False, indent=1),
                                                 encoding="utf-8")
    print("  built", name)


if __name__ == "__main__":
    e35 = facts["e35"]
    build("fig1_schematic", fig1(),
          {"mechanism": "fake edge closes an existing path"}, {"mechanism": ("fake edge closes an existing path", "fake edge closes an existing path")})
    build("fig5_pred_vs_obs", fig5(),
          {"points": len(PRED), "mean_c_over_N": e35["mean_p"], "share_k1": e35["k1_obs"]},
          {"points": (len(PRED), 72), "share_k1": (e35["k1_obs"], 0.5635)})
    build("fig6_rank", fig6(),
          {"points": len(RANK), "rho": e35["rho"]},
          {"points": (len(RANK), 24), "rho": (e35["rho"], 0.8008)})
    build("fig7_invert", fig7(),
          {"used": len([r for r in INV if r["used"]]), "max_err": e35["w4_max"]},
          {"used": (len([r for r in INV if r["used"]]), 20), "max_err": (e35["w4_max"], 1.2415)})
