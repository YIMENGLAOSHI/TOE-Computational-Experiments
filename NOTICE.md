# NOTICE

本项目是**编排层**，不是任何上游模块的替代品。归属与边界如下：

| 引用对象 | 用途 | 真源归属 | 本项目允许做的事 |
|---|---|---|---|
| `CDSI` | BarNet / 兼容矩阵 B / Km / Kσ / tension-only / 几何层级 | YIMENGLAOSHI/CDSI | 版本化 adapter 调用；不可导入时给出 `.reference` 命名的小型复现，仅用于 L1 结构性断言 |
| `hoptether` | 系留跳跃 ODE、RK4、360 格点判据 | YIMENGLAOSHI/hoptether | 复现公式并**新增**事件定位对照；不复用其 E4 结论 |
| `cavewire` | 复合绳电/力/通信可行域 | YIMENGLAOSHI/cavewire | 把常量迁移为带来源/单位的参数表；**不**升级为实测 |
| `garden-simulator` | 仓库依赖图规则传播 | YIMENGLAOSHI/garden-simulator | 仅结构分析；显式拒绝其进入物理 rhs，并携带其被真实数据否证的记录 |
| `garden-sim2real` / `garden-benchmark` / `garden-gatekeeper` / `garden-sindy-null` / `garden-opt-baseline` | 保真度 / 基准 / 验收闸 / 零模型 / 基线 | YIMENGLAOSHI 花园线 | 作为 L3/L4 协议引用，不复制其领域结论 |
| `TOE-SYLVA` | 理论主张、Lean 形式化、证据政策 | YIMENGLAOSHI/TOE-SYLVA | 只引用 claim/equation 编号（`claims/`），不复制理论正文 |

## 上游代码来源

`toe_cx/adapters/` 中的公式转写自上述仓库 `main` 分支 2026-12-24/25 的可读内容，
逐文件标注 `pinned` 字段。转写不等于权威：凡上游可导入，adapter 返回 `path=upstream_import`；
否则返回 `path=reference_reimplementation`，且 model_id 带 `.reference` 后缀，
回执因此不可能被误读成上游运行结果。

## 不做的事情

- 不声称任何 TOE/CNF 物理结论已被验证。
- 不把 `d_s`、`d_B`、秩、零模、层级重采样解释为时空维数、规范自由度或 RG 流。
- 不复用 PFE、node-fatigue-surrogate 的领域数值结论（两者已归档，仅取其方法与判据风格）。
