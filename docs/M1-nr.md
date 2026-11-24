# M1-b：38.212 BG1 / BG2

目标：把 M0 的自造 4×8 QC 码换成 5G NR 的两张标准基图，先让编码、校验闭环，
再谈速率匹配和 Polar。

## 表来源

- 3GPP TS 38.212 基图移位系数（BG1 46×68、BG2 42×52）。
- 转录自 NVlabs/sionna v2.0.1：
  `src/sionna/phy/fec/ldpc/codes/5G_bg1.csv`、`5G_bg2.csv`。
- 原始 CSV 保留在 `data/nr/`；`tools/gen_nr_tables.py` 生成
  `crates/wave-fec/src/nr_tables.rs`（BG1 316 个非零块、BG2 197 个）。

## 实现

- `BaseGraph::{Bg1, Bg2}`；lifting 集为 38.212 表 5.3.2-1 的 8 组 51 个值。
- `NrCode::new(bg, z)` 构造该 lifting 下的行表；`K = Kb * Z`（BG1 Kb=22、BG2 Kb=10），
  `N = Nb * Z`，码率分别为 22/68≈0.324、10/52≈0.192。
- 编码按 RU 结构：前 4 个校验块由 4×4 校验核解出，其余校验块按行回代。
  没有做 4Z×4Z 通用矩阵求逆。
- 校验核对 H 逐行做循环移位异或，直接验 `H·c=0`。
- 解码是通用分层归一化 min-sum（α=0.8、syndrome 早停），比特按完整 `N` 输出。

### 特殊校验核

表里有两类 lifting 集不满足“通用核”移位：

| 基图 | 集 | 结构 |
|---|---|---|
| BG1 | i_ls=6 | 行 0 的 P_A 是单位阵，行 1 多一个 105 移位 |
| BG2 | i_ls=3 / 7 | 行 0 与行 3 的移位从 0 变 1 |

这两类都单独处理；对应 Z 全部通过 `H·c=0`。

## 验证

- `encode_syndrome_all_lifting_sets`：BG1/BG2 各 8 个 lifting 集（取每集最大 Z），
  编码后逐行校验全过，信息位保持。
- `special_cores_syndrome`：BG1 z=208、BG2 z=56/120 专项。
- `encode_decode_clean_all_special_cores`：BG1 z=384/208、BG2 z=384/56/120，
  干净 LLR 解码全部收敛、信息位还原。
- `reference_vectors_bit_exact`：与独立实现 **py3gpp 0.6.0** 逐位对拍，
  BG1 z=384/208、BG2 z=384/120 四组，**0 位差异**。py3gpp 内部 Sionna 与
  Thangaraj 两条编码路径先互相校验一致，向量才落盘；生成脚本
  `tools/gen_ref_vectors.py`，向量在 `data/nr/vectors/`。
- `reference_rate_match_bit_exact`：8 组速率匹配向量（BG1/BG2、rv=0..3、
  QPSK/16QAM/64QAM）与 py3gpp 逐位一致。
- `select_lifting_picks_minimum`：按 `Kb·Z >= k` 选最小 Z。

## 速率匹配（38.212 5.4.2）

`NrCode::rate_match(cw_full, E, rv, Qm)`：

1. 打孔前 `2Z` 系统位，得到长度 `N-2Z` 的循环缓冲。
2. 按 `rv` 起点 `k0` 循环取 `E` 位；`k0` 为
   BG1 `{0,17,33,56}Z`、BG2 `{0,13,25,43}Z`。
3. 按 `Qm` 做 bit interleaving（38.212 5.4.2.2）。

当前假设无 limited buffer（`Ncb = N-2Z`），也没有 filler 位。

## 读数（release，本机）

| 基图 | Z | K | N | 码率 | 编码 | 解码 f32（1 轮收敛） |
|---|---:|---:|---:|---:|---:|---:|
| BG1 | 384 | 8448 | 26112 | 0.324 | 71.2 Mbps | 672.5 µs/码字，38.8 Mbps |
| BG1 | 208 | 4576 | 14144 | 0.324 | 70.0 Mbps | 371.0 µs，38.1 Mbps |
| BG2 | 384 | 3840 | 19968 | 0.192 | 56.8 Mbps | 378.1 µs，52.8 Mbps |
| BG2 | 56 | 560 | 2912 | 0.192 | 50.1 Mbps | 66.7 µs，43.7 Mbps |

原始读数：`docs/results-m1-nr.txt`。

## 未做 / 边界

- **没有做速率匹配的 limited buffer / filler**：`Ncb` 固定为 `N-2Z`，
  BG2 的 filler 位与码块分段未实现；`rate_match` 不接受 `-1` 占位。
- **BG2 只做 Kb=10**：`Kb=6/8/9` 的分段与 filler bits 未做。
- 解码器是标量，未做 NR 的 batch / AVX2；z=384 单码字 672 µs，离“高性能”还远。
- 没有 Polar。
