# M1：38.214 TBS 量化与 LBRM `N_ref`

## 做了什么

`wave-fec/src/tbs.rs`：

- `n_re_per_prb(symbols, dmrs, overhead)`：`12·symbols − dmrs − overhead`；
- `n_re_total(n_re_prime, n_prb)`：`min(156, N'_RE)·n_prb`；
- `tbs(n_re, r_x1024, qm, layers)`：完整的 38.214 5.1.3.2 量化；
- `tbs_lbrm(n_re_prime, max_prb, n_prb, layers)`：PRB 截到 `max_prb`，
  码率固定 948/1024、Qm=8；
- `n_ref(tbs_lbrm, c, qm, layers)`：`floor(TBS_LBRM/(C·Qm·v))`；
- `n_cb(n, n_ref)`：`min(N, N_ref)`。

`N_info <= 3824` 用 38.214 表 5.1.3.2-1 的 93 个候选值向上取整；
`N_info > 3824` 按 `n = floor(log2(N_info−24))−5` 量化，再按
`R<=1/4` / `N_info'<=8424` / 其余三种分支算 `8C·ceil((N_info'+24)/(8C))−24`。

4 个测试：小 TBS 落在表内、TBS 随码率单调、大 TBS 满足 `(TBS+24)%8==0`、
LBRM 截 PRB 后变小且 `N_ref` 为正。

## 读数（`wave-bench nr_tbs`）

273 PRB、每 PRB 144 RE（13 符号、12 个 DMRS RE）、总 `N_RE=39312`：

| R×1024 | Qm | v | TBS | TBS_LBRM(100 PRB) | N_ref(C=4) |
|---:|---:|---:|---:|---:|---:|
| 120 | 2 | 1 | 9216 | 106576 | 13322 |
| 120 | 2 | 4 | 36936 | 426336 | 13323 |
| 449 | 2 | 4 | 139376 | 426336 | 13323 |
| 948 | 8 | 4 | 1179864 | 426336 | 3330 |

`TBS_LBRM` 对同一 `max_prb` 不随 R/Qm 变，因为它按 948/1024、Qm=8 计算；
`N_ref` 随 Qm/v 变，这是 `N_ref` 公式的分母。

## 边界（别把它当完整 UE 模型）

- **没有 MCS 表选择**：调用方直接给 `R×1024/Qm`；38.214 表 5.1.3.1-1/2/3
  的 RNTI/`mcs-Table` 分支不在本仓库。
- **没有 UE 的 `N_soft` 能力参数**。这里只按 38.212 5.4.2.1 的意图用
  `TBS_LBRM/(C·Qm·v)` 估 `N_ref`；真实 UE 的软缓存分区还要 `N_soft`、
  `K_MIMO`、`M_DL_HARQ`、`M_limit`，以及 UE 类别/能力信令。把本模块
  的 `N_ref` 当“UE 软缓存已建模”是错的。
- 38.214 表 5.1.3.2-1 的 93 个值按公开表转录，测试只验证结构与边界，
  没有逐项对 3GPP 原表做机器比对。
- `tbs_lbrm` 的 `max_prb` 是显式入参，没有实现 38.212 表 5.4.2.1-1 的
  带宽→最大 PRB 映射。
