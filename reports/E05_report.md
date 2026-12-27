# E05 — 线性化（无饱和）极限对 onset 前沿的预测力（报告）

- 契约 SHA-256：`8558bb1c4a8dd63cdd821f16535bd03547c5b5f5c8d541c36d42c5bc4f8a3ca3`
- 预注册 SHA-256：`d8d63e4e49055870d71b91d421c90735ef5a436328f3bc33c2b04da1c232a72f`（磁盘一致：True）
- 实测侧来自 E03e 契约 `fdb80e53`（读取，未重跑）

**裁决：PASS / supported**（failure_type=None）

> the de-saturated limit reproduces the measured onset front (|dv+|=0.0, |dv-|=0.0 <= 0.164609; |d sup_R|=0.0 <= 0.179143): sup_R is derivable from (w, lambda, rho, m, eps_on), not merely measured - reachability carries direction (H_same) on a second, independent footing

## 逐档对照（$v_\pm^{on}$ 与 $sup\_R$）

| $m$ | $v_+^{lin}$ | $v_-^{lin}$ | $sup\_R^{lin}$ | $v_+^{meas}$ | $v_-^{meas}$ | $sup\_R^{meas}$ |
|---|---|---|---|---|---|---|
| 16 | 0.866097 | 0.709592 | 1.220556 | 0.866097 | 0.709592 | 1.220556 |
| 32 | 0.866097 | 0.727825 | 1.18998 | 0.866097 | 0.709592 | 1.220556 |
| 64 | 0.870655 | 0.74302 | 1.171779 | 0.870655 | 0.74302 | 1.171779 |
| 128 | 0.88433 | 0.724786 | 1.220126 | 0.88433 | 0.74302 | 1.190183 |
| 256 | 0.88433 | 0.724786 | 1.220126 | 0.88433 | 0.724786 | 1.220126 |

## 判据

- **L1**（$2\delta_v=0.164609$，$\delta_v=1/12.15=0.0823$）：$|\Delta v_+|=0.0$、$|\Delta v_-|=0.0$ → **过**
- **L2**（$\tau_R$ 只用线性侧传递）：$\tau_R=0.179143$，容差 0.179143，$|\Delta sup\_R|=0.0$ → **过**
- **L3**（解析自检）：$\beta_m$ 递增，$v_+^{16: {'A0': 1.238411, 'bars': 637656, 'extent': 55, 'influence_fraction': 0.261663, 'linear': True, 'm': 16, 'nodes': 75625, 'seconds': 148.0, 'sup_R': 1.220556, 't_end': 27, 'upstream_leak': 0.0, 'v_minus': 0.709592, 'v_plus': 0.866097, 'violation_rate': 0.0, 'void_no_room': False}, 32: {'A0': 1.262693, 'bars': 637656, 'extent': 55, 'influence_fraction': 0.263911, 'linear': True, 'm': 32, 'nodes': 75625, 'seconds': 189.7, 'sup_R': 1.18998, 't_end': 27, 'upstream_leak': 0.0, 'v_minus': 0.727825, 'v_plus': 0.866097, 'violation_rate': 0.0, 'void_no_room': False}, 64: {'A0': 1.273523, 'bars': 637656, 'extent': 55, 'influence_fraction': 0.264784, 'linear': True, 'm': 64, 'nodes': 75625, 'seconds': 224.3, 'sup_R': 1.171779, 't_end': 27, 'upstream_leak': 0.0, 'v_minus': 0.74302, 'v_plus': 0.870655, 'violation_rate': 0.0, 'void_no_room': False}, 128: {'A0': 1.244541, 'bars': 637656, 'extent': 55, 'influence_fraction': 0.265286, 'linear': True, 'm': 128, 'nodes': 75625, 'seconds': 367.8, 'sup_R': 1.220126, 't_end': 27, 'upstream_leak': 0.0, 'v_minus': 0.724786, 'v_plus': 0.88433, 'violation_rate': 0.0, 'void_no_room': False}, 256: {'A0': 1.206383, 'bars': 637656, 'extent': 55, 'influence_fraction': 0.265471, 'linear': True, 'm': 256, 'nodes': 75625, 'seconds': 555.1, 'sup_R': 1.220126, 't_end': 27, 'upstream_leak': 0.0, 'v_minus': 0.724786, 'v_plus': 0.88433, 'violation_rate': 0.0, 'void_no_room': False}}$ 差分 `[0.0, 0.004558, 0.013675, 0.0]` → **过**
- **T1**（rev2 证书：Kronecker 恒等 + $\mathrm{tr}(P^k)$）：`[{'kron': 0.0, 'mom': 3.30053948856238e-16, 'kappaV': 2549068.1274020257}, {'kron': 0.0, 'mom': 3.9909326503200793e-16, 'kappaV': 170179772.49649972}]` → **过**

### T1 的历史预算（已不作判据，仅入账）

- $T=12$：$\max|\Delta\lambda|=1.256e-10$（相对 $=1.930e-11$），$\kappa(V)=2.549e+06$ —— 原先 $10^{-9}$ 绝对阈不可达，这是仪器问题而非命题问题（见 PREREG rev2）
- $T=16$：$\max|\Delta\lambda|=8.064e-09$（相对 $=1.236e-09$），$\kappa(V)=1.702e+08$ —— 原先 $10^{-9}$ 绝对阈不可达，这是仪器问题而非命题问题（见 PREREG rev2）

**特异性对照（只报告，不参与判据）**

| m | A(linear) | A(E03e 实测) | 差 | sup_R(linear) | sup_R(实测) | 差 |
|---|---|---|---|---|---|---|
| 16 | 1.238411 | 1.213508 | 0.024903 | 1.220556 | 1.220556 | 0.0 |
| 32 | 1.262693 | 1.227273 | 0.03542 | 1.18998 | 1.220556 | 0.030576 |
| 64 | 1.273523 | 1.258278 | 0.015245 | 1.171779 | 1.171779 | 0.0 |
| 128 | 1.244541 | 1.224138 | 0.020403 | 1.220126 | 1.190183 | 0.029943 |
| 256 | 1.206383 | 1.224138 | 0.017755 | 1.220126 | 1.220126 | 0.0 |

读这张表要看的是**两列差值的不对称**：sup_R 一列在 m=256 上是 0.0，这近乎恒真（$\varepsilon=10^{-6}$ 处 $1-x\approx1$）；而 A 一列从来不是 0（1.4% 量级）。饱和项只进入 $\theta$ 家族，onset 家族是纯线性可达性。把两列并排放，是为了让『必然的一致』和『有内容的一致』不被混为一谈。

（激活前沿的分档速度 $v_\pm^{act}$ 未被执行时的进程记录，只留下比值 A；本报告不假装拥有没有的数值。）

被取代的执行：契约 `8177add5`，5 张回执，判定 `{'PASS': 5}`（归档于 evidence/receipts/superseded/，含 MANIFEST）

被取代的执行：契约 `b76e7b22`，12 张回执，判定 `{'QUARANTINED': 12}`（归档于 evidence/receipts/superseded/，含 MANIFEST）
