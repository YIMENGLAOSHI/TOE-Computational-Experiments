# data/raw

只读原始输入。当前 E01 的输入是**由种子确定性生成的合成图**，不落盘二进制；
落盘的是 `data/derived/E01_cells.json`（每格聚合）与 `E01_rows.json`（逐种子明细）。

约定：任何真实设备/公共数据集进入本目录前，必须先在 `claims/` 登记来源、许可与脱敏级别，
并在契约 `artifact_refs.inputs_sha256` 里出现；否则 CI 拒绝。
