# null_models

E01 使用的零模型与代理模型（生成器在 `toe_cx/graphfamilies.py`）：

| 名称 | 构造 | 用来否证什么 |
|---|---|---|
| `empty_graph` | 同节点、零边 | 估计量是否会凭空报出传播；触发即 `tool_wrong` |
| `shuffled_links` | 同节点、同链接数、随机前向重连 | 结论是否只依赖链接密度 |
| `degree_preserving_rewire` | 桶保持的边交换 MCMC，入/出度序列逐点不变 | **几何 vs 度分布**：C2 判据要求与主模型显著分离 |
| `random_layered` | 相邻桶二部随机边 | 规则几何是否是必要条件 |

规则（方案 4.2.1）：任何标度律、维数或代理结论，若与匹配零模型不可区分，直接判
`INCONCLUSIVE` 或 `FAIL`，不得报告为阳性。
