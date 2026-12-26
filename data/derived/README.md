# data/derived

E01 的派生数据（可由 `python -m experiments.E01.run_e01 --mode full` 重建）：

- `E01_cells.json`：每格（图族 × 规模）的中位数聚合、收敛阶梯、Bootstrap CI
- `E01_rows.json`：逐种子原始行（`--mode full` 才有；`--mode rewrite` 复用聚合不落此件）

`--mode rewrite` 只重算裁决与回执，不重跑仿真，用于协议修订后的追溯重发（旧的会被 supersede）。
