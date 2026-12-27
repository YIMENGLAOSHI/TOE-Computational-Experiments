# E03f — sup_R 有没有渐近值（m 推到 512）

- 契约 SHA-256：`5fa44ecb949bd23c0752604f2a9fcc0c6c19365e84f05757290092e4260c659d`
- 预注册 SHA-256：`a449296767037933754e48ced238b3bbcd46b3118560e74fd590c63d32c32173`（磁盘一致：True）

**裁决：PASS / supported**（failure_type=None）

> sup_R(512) = [1.220126, 1.220126] holds at or above 1.1 with residual <= 0.05 and exact mirroring: E03e's H_same survives refinement and may be read as stable at the graded pair. Not stronger than that: m_sensitivity shows raw fields still refining between 256 and 512 while the two fitted slopes repeat, so what is demonstrated is estimator-stability at the pair, not a proof of a limit

## F0：先用今天的 runner 重算 E03e 已归档的那一档

- `T12|ax0|rho1.0`：逐位相同
- `T25|ax0|rho0.35`：逐位相同
- `T25|ax1|rho0.35`：逐位相同

## 阶梯（$sup\_R$，两轴）

| 轴 | 16 | 32 | 64 | 128 | 256 | **512** | 残差(256→512) | F1 |
|---|---|---|---|---|---|---|---|---|
| 0 | 1.220556 | 1.220556 | 1.171779 | 1.190183 | 1.220126 | **1.220126** | 0.0 | ✓ |
| 1 | 1.220556 | 1.220556 | 1.171779 | 1.190183 | 1.220126 | **1.220126** | 0.0 | ✓ |

## 其余判据

- **F2** $\rho=1$ 精确性（$m=512$）：通过（逐位为 1）
- **F3** 锥序（容差 $1/W$，E03d rev10）：0 违反
- **F4** 对合：$|\Delta sup\_R|=0.0 \le 0.05$ → 过
- 带归属：[{'axis': 0, 'sup_R_512': 1.220126, 'band': 'C_same'}, {'axis': 1, 'sup_R_512': 1.220126, 'band': 'C_same'}]

## 与 E03e 的措辞关系（这条必须写清）

E03e 的 $H_{same}$ 原文是"在冻结残差对 $(128,256)$ 下一致"。本协议**只有在 F1 通过且带归属给出单一结果时**，才有资格把它改写成渐近陈述；若 F1 不过，E03e 的原话必须原样保留，不得添加"极限/渐近"字样。

另外记录价格：两格 $m=512$ 的实测耗时见下表，没有便宜代理可用（E06 §0e 已否证位移代理）。


## $m=256\to512$：原始场还在动吗（这条决定「收敛」二字的分量）

| 格 | 逐位相同的字段数 | 仍在变化的字段（相对变化） |
|---|---|---|
| `T25|ax0|rho0.35` | 6 | A0:0.016949, activation_fraction:0.001126, cone_slack:0.023197, influence_fraction:0.0004, onset_delay_mean:0.001567, vm0:0.017242 |
| `T25|ax1|rho0.35` | 7 | A1:0.016949, activation_fraction:0.001126, cone_slack:0.023197, influence_fraction:0.0004, onset_delay_mean:0.001567 |

结论的边界就在这里：F1 比的是**两条 OLS 斜率之比**，而斜率建立在整数半径上，所以它**可以在动力学仍在细化时逐位重复**。表里只要出现「斜率相同而 $A_0$ 与均值在变」，说明是估计量对 $m$ 不再敏感，而非系统已收敛。因此 E03f 的 supported 只许可「在冻结档位对上稳定」这一表述，**不许可**「已证明极限存在」。

## 被取代的执行

[{"contract_prefix": "8177add5", "status": "superseded by contract 8558bb1c (E05, report-layer enrichment only)", "verdict_tally": {"PASS": 5}, "receipt_count": 5}, {"contract_prefix": "b76e7b22", "status": "superseded by contract fdb80e53 (E03e rev2)", "verdict_tally": {"QUARANTINED": 12}, "receipt_count": 12}]

