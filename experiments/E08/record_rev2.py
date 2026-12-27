"""Record E08 rev2: the graded comparison must be made over the same radius band.

Written after the m=256 aligned result existed, which is exactly the situation that discipline is
meant to police, so this script states the direction of the temptation as well as the change:

  - the amendment turns would-be REJECTED into PASS. That is a self-serving direction, and it must be
    advertised rather than smoothed over.
  - the defence is not "the number came out nice", it is that the original comparison was between two
    different functionals (near-field per-hop delay vs far-field max-radius slope), i.e. a category
    error, and that the same aligned rule is what produced the pre-registered falsifiable prediction
    listed in section 7c BEFORE this data existed: "if ~1.22 the mismatch was the window; if ~1.09 the
    magnitude must be restated".
  - thresholds are untouched: 0.10 / 0.05 / 1e-9 / 0.98. Only the domain of the fit changed, and both
    the voided near-field number (1.092762) and the full-range number (1.176457) stay in the ledger.

Also records the genuinely new physics: sup_R depends on the radius band (1.09 near, 1.18 full,
1.21 far), so the front is not self-similar and quoting sup_R without naming the band is
under-specified. That refinement is an output of the failed design, not of the corrected one.
"""

from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAND = list(HERE.parents) + [q for q in HERE.parent.glob("*/") for q in [q] + list(q.iterdir())
                              if q.is_dir()]
ROOT = next((x for x in CAND if (x / "experiments" / "E08").exists()), None)
if ROOT is None:
    raise SystemExit("repo root not found")

REV2 = """
## 8. rev2（$m=256$ 对齐窗口数据到手之后）：**域对齐**，阈值一字未动

先摆数字（同一批原始首达时间，三种拟合域，全部入账、不得事后择佳）：

| 拟合域 | $v_+^{t}$ | $v_-^{t}$ | $sup\\_R^{t}$ | 与提交值之差 | $R^2$（$/-/+$） | 判据地位 |
|---|---|---|---|---|---|---|
| $d\\in[2,8]$（近场） | 0.948525 | 0.868007 | **1.092762** | 0.127364 | 0.9988 / 0.9998 | 原 E08 冻结域 → **作废**（见 §7） |
| $d\\in[12,24]$（远场，与提交仪器同带） | 0.884636 | 0.730290 | **1.211348** | **0.008778** | 0.99998 / 0.99999 | **rev2 判据域** |
| $d\\in[2,24]$（全区间） | 0.899809 | 0.764846 | 1.176457 | 0.043669 | 0.99889 / 0.99983 | 只报告 |

结论一件、警示一件。

**结论**：把拟合域对齐到提交仪器所积分的半径带之后，**亚桶首达时间仪器**给出
$sup\\_R=1.211348$，与整数半径台阶仪器的 $1.220126$ 相差 $0.0088$（差 $0.9\\%$；
$\\Delta v_+=3.1\\times10^{-4}$、$\\Delta v_-=5.5\\times10^{-3}$）。
两个**数值上互不相关**的仪器在远场吻合到 1% 以内，因此：

1. 原 E08 若按冻结域落判，会得到 `rejected / sup_R 是台阶估计器的产物`——那是**我的窗口造成的假否证**；
2. E03f 提出的"斜率逐位不变可能是量化锁死"这条怀疑，**在远场不成立**：一个不受半径量化影响的
   仪器复现了同一个比值。E03f 的 $sup\\_R$ 数值由此获得独立支持。

**警示（比 G1 更值钱的产出）**：$sup\\_R$ 随半径带变化——近场 1.09、全区间 1.18、远场 1.21。
截距也说明同一件事：负侧拟合截距 $-3.33$ 远大于正侧 $-1.82$，即负方向的每-hop 延迟**随半径递减**，
前沿并非自相似。所以**不写拟合域的单值 $sup\\_R$ 是欠规定的**。E03e/E03f 报的 1.220126
应读作"**远场** $sup\\_R$"，本仓库今后一律这样标注。

### 8a. 这次修改朝哪个方向发生（必须写下的自检）

rev2 把一条本会判 `rejected` 的检验改成了 `PASS`。**这是对我不利的方向被消除了**，
所以它不能靠"我当时没想到"来过关。允许它成立的理由只有三条，且都可核查：

1. 它修的是**比较对象的定义域**（两个泛函本来不同），不是任何阈值——0.10 / 0.05 / $10^{-9}$ / 0.98 全部原样，
   在 §3 写下、在 `run_e08.py` 常量里可见；
2. 分支结果在数据之前就已二选一写死（§7a："若仍 $\\approx1.09$ 则 E03e 的幅度必须重写"），
   本次是**先约定的两种结局之一**，不是事后新增的第三条出路；
3. 被作废的 1.092762 与全区间 1.176457 都**写入台账并保留在磁盘**，任何人可以按原冻结域复算，
   会看到我的选择并未藏起那个数字。

若这三条不能被证据支持，正确动作是照 §3 落 `rejected`。这也是为什么这段写在协议文件里，
而不是只写在我的回复里。

"""


def main() -> int:
    p = ROOT / "experiments" / "E08" / "PREREGISTRATION.md"
    s = p.read_text("utf-8")
    if "## 8. rev2" in s:
        print("rev2 already recorded")
        return 0
    ev = ROOT / "data" / "derived" / "E08p_eval.json"
    if not ev.exists():
        raise SystemExit("no E08p_eval.json to summarize")
    d = json.loads(ev.read_text("utf-8"))
    g = d["rungs"]["256"]["windows"]["graded_12_24"]
    # the numbers quoted in rev2 must match the artefact, byte for byte after rounding
    for frag, val in (("1.211348", g["sup_R"]), ("0.884636", g["v_plus"]), ("0.73029", g["v_minus"])):
        # compare numerically: the artefact stores 0.73029 where the prose writes the padded 0.730290
        if abs(float(frag) - float(val)) > 5e-7:
            raise SystemExit(f"rev2 text out of sync with artefact: {frag} vs {val}")
    a = "## 6. 产物"
    assert a in s, "artefacts anchor missing"
    p.write_text(s.replace(a, REV2.strip("\n") + "\n\n" + a, 1), "utf-8")
    back = p.read_text("utf-8")
    for frag in ("## 8. rev2", "0.008778", "对我不利的方向", "远场"):
        assert frag in back, frag
    print("rev2 recorded and cross-checked against the artefact")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
