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

### P1 新增向量（Kb=6/8/9、分段、filler、Ncb 边界）

生成脚本 `tools/gen_p1_vectors.py`；向量在 `data/nr/vectors/`。

- `reference_bg2_small_kb_bit_exact`：BG2 `Kb=6/8/9`、`Z=18/40/72` 三组，
  `K=108/320/648`，与参考逐位一致。**参考不是 py3gpp 编码器**：py3gpp 0.6.0
  的 `nrLDPCEncode` 固定按 `Zc=K/10` 建矩阵，`Kb<10` 时 `4×KbZ` 子矩阵乘
  长度 `K` 向量直接报 matmul 维度错（已实测 108/320/648 三组都失败）。这里
  用 Sionna `bg2.csv` 的基图 + 通用 GF(2) 高斯消元求校验位，并回代验证
  `H·c=0`；是独立编码路径，但不是第三方库编码器输出，证据等级按此标注。
- `reference_segmentation_bit_exact`：py3gpp
  `nrCodeBlockSegmentLDPC` 四组（BG1 500/9000、BG2 1200/9001），逐位比较
  载荷、零填充、CRC24B 和末尾 filler 位置。BG2 9001 专门覆盖最后一段
  少 2 位、先补 0 再算 CRC 的情况。
- `reference_filler_rate_match_bit_exact`：py3gpp 分段→编码→
  `nrRateMatchLDPC` 三条（BG1 500 E=2000、BG1 9000 两段 E=12000、
  BG2 1000 rv=1 E=2080），逐位一致。py3gpp 没有显式 `Ncb`，这里按
  `Ncb=N-2Z` 对拍；它验证的是 **filler 跳过 + Qm 交织 + 多段 E 分配**，
  **不验证显式 limited buffer `Ncb` 截断**。
- `reference_explicit_ncb_rate_match`：三条 `Ncb<N` 向量（BG1 `Ncb=1000/1200`、
  BG2 `Ncb=3000`，rv=1/2/3）。码字来自 py3gpp；`k0` 缩放、filler 跳位、
  重复和 Qm 交织由独立 Python 循环缓冲模型生成。py3gpp 的
  `nrRateMatchLDPC` 没有 `Ncb` 参数，所以这条只对拍选择逻辑，不冒充
  py3gpp 原生输出。

## 速率匹配（38.212 5.4.2）

`NrCode::rate_match(cw_full, E, rv, Qm)`：

1. 打孔前 `2Z` 系统位，得到长度 `N-2Z` 的循环缓冲。
2. 按 `rv` 起点 `k0` 循环取 `E` 位；`k0 = floor(offset·Ncb/N)·Z`，BG1
   `offset={0,17,33,56}`、BG2 `{0,13,25,43}`，`N=N-2Z` 是打孔后长度。
   `Ncb<N` 时起点会随缓冲长度缩放，不能再用固定的 `offset·Z`。
3. 按 `Qm` 做 bit interleaving（38.212 5.4.2.2）。

当前实现 `rate_match_limited(cw, filler, E, rv, Qm, Ncb)`：

- `filler` 是码块**末尾**已知为 0 的位数；选取循环缓冲时跳过这些位置。
- `Ncb` 由调用方显式给出（≤ `N-2Z`），超出 `Ncb` 的位置不传。
- 旧接口 `rate_match(...)` 等价于 `filler=0, Ncb=N-2Z`，已有对拍向量不变。

反向 `rate_dematch_limited(...)` 把 `E` 个 LLR 解交织、按同样的跳位规则填回
长度 `N` 的缓冲：filler 位置直接置 `+1e6`（已知 0），打孔位置保持 0（擦除），
重复位置 LLR 相加。旧接口同样等价于 `filler=0, Ncb=N-2Z`。

闭环测试三档：

- BG1 500 bit、filler=28、E=2000（超过可传长度，发生重复），解码还原；
- BG1 9000 bit 两段、`Ncb=8000`、每段 E=8000，解码 + CRC24B 还原；
- 同码但 `Ncb=1000`、E=1000：系统位丢太多，CRC 拒绝，返回 `None`。

`Ncb` 不是自动从 TBS_LBRM 推的；这一层只实现缓冲形状，不实现高层 HARQ 参数。

集成读数（50 次编码 / 50 次解码，原始 `docs/results-m1-nr-lbrm.txt`）：

| 基图 | TB | C | Z | Ncb | E0 | 编码 | 解码（20 轮上限） |
|---|---:|---:|---:|---:|---:|---:|---:|
| BG1 | 500 | 1 | 24 | 1584 | 2000 | 56.8 Mbps | 16.8 Mbps |
| BG1 | 9000 | 2 | 208 | 8000 | 8000 | 60.7 Mbps | 12.6 Mbps |
| BG2 | 8000 | 3 | 288 | 12000 | 9000 | 35.8 Mbps | 7.7 Mbps |

E0 是第一段的 E；解码 Mbps 按 TB 信息位算，含 20 轮上限。

## 码块分段（38.212 5.2.2，DL-SCH 形状）

`TbSegmenter::new(bg, b)` 接受**已经加过 TB CRC24A** 的传输块：

- `Kcb`：BG1 `22×384=8448`，BG2 `10×384=3840`。
- `B <= Kcb`：`C=1`、`K=B`，**不额外加 CRC24B**。
- `B > Kcb`：`C=ceil(B/(Kcb-24))`、`K'=ceil(B/C)+24`，每段加 CRC24B；
  最后一段不足 `ceil(B/C)` 的数据位补 0 后再算 CRC24B，重组时按 `B` 截掉。
- `Kb`：BG1 固定 22；BG2 按 **`B`** 取 `6 (<192) / 8 (192–560) / 9 (560–640) / 10 (>640)`。
  `Kb` 小于 10 时删掉系统列 `Kb..9`，校验列整体左移，这是截断而不是补零。
- `K=Kb×Z`；`K'=K-F`。按 `K'` 选 lifting `Z`，布局是
  `[payload][CRC24B][filler]`，filler 在**末尾**（38.212 5.2.2：
  `c_rk=<NULL>, k=K'..K-1`）。
- 解码要求每段 LDPC **收敛**且 CRC24B 通过，再拼回传输块；不收敛直接拒绝。
  这是必要的：全零帧的 CRC24B 余数也是 0，单看 CRC 会假通过。

读数（100 次编码 / 100 次解码，release，原始
`docs/results-m1-nr-segment.txt`）：

| 基图 | TB | Kb | C | Z | K_full | N | filler | 编码 | 解码（20 轮上限） |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BG1 | 500 | 22 | 1 | 24 | 528 | 1632 | 28 | 43.9 Mbps | 21.4 Mbps |
| BG1 | 9000 | 22 | 2 | 208 | 4576 | 14144 | 52 | 112.3 Mbps | 15.4 Mbps |
| BG2 | 100 | 6 | 1 | 18 | 108 | 864 | 8 | 39.0 Mbps | 10.8 Mbps |
| BG2 | 300 | 8 | 1 | 40 | 320 | 2000 | 20 | 71.0 Mbps | 14.3 Mbps |
| BG2 | 600 | 9 | 1 | 72 | 648 | 3672 | 48 | 78.6 Mbps | 11.8 Mbps |
| BG2 | 1200 | 10 | 1 | 120 | 1200 | 6240 | 0 | 94.5 Mbps | 13.8 Mbps |
| BG2 | 8000 | 10 | 3 | 288 | 2880 | 14976 | 189 | 85.4 Mbps | 12.2 Mbps |

小 TB 的吞吐被固定开销拖低是正常的；解码 Mbps 按 TB 信息位算，且上限 20 轮。
这里证明分段、`Kb` 截断、CRC24B、filler 布局和重组闭环，不是吞吐极限。`Kb=6/8/9`
的四组都额外检查了编码后 `H·c=0`，不是只靠解码器自证。

## 读数（release，本机）

| 基图 | Z | K | N | 码率 | 编码 | 解码 f32（1 轮收敛） |
|---|---:|---:|---:|---:|---:|---:|
| BG1 | 384 | 8448 | 26112 | 0.324 | 135.7 Mbps | 483.6 µs/码字，54.0 Mbps |
| BG1 | 208 | 4576 | 14144 | 0.324 | 130.5 Mbps | 270.6 µs，52.3 Mbps |
| BG2 | 384 | 3840 | 19968 | 0.192 | 107.1 Mbps | 284.4 µs，70.2 Mbps |
| BG2 | 56 | 560 | 2912 | 0.192 | 92.0 Mbps | 39.5 µs，73.7 Mbps |

原始读数：优化前 `docs/results-m1-nr.txt`，去模后 `docs/results-m1-nr-scratch.txt`。
热循环里每 lane 的 `% Z` 是主要开销；改成一次取模 + 进位回绕后，编码约 1.9×、
解码约 1.4×。工作区复用本身几乎无收益。

## BER（BG1/BG2，Z=384，50 码字，固定种子）

| Eb/N0 | BG1 rate 0.324 | BG2 rate 0.192 |
|---:|---:|---:|
| -1.0 dB | 2.56e-1 / FER 1.00 | 3.14e-1 / FER 1.00 |
| -0.5 dB | 2.41e-1 / FER 1.00 | 2.96e-1 / FER 1.00 |
| 0.0 dB | 2.20e-1 / FER 1.00 | 1.81e-1 / FER 0.90 |
| 0.5 dB | 1.34e-1 / FER 0.94 | 0 / FER 0 |
| 1.0 dB | 0 / FER 0 | 0 / FER 0 |
| 1.5 dB | 0 / FER 0 | 0 / FER 0 |
| 2.0 dB | 0 / FER 0 | 0 / FER 0 |

50 码字的 BER 分辨率约 8e-7/bit（BG1）与 1e-6（BG2），瀑布区只有两三个点，
不能拿来报精细门限；它证明的是解码器在真实 AWGN 下会随 SNR 单调收敛。
原始读数：`docs/results-m1-nr-ber.txt`。

## AVX2 8 路批解码

`wave-simd::NrAvx2Scratch`：8 条码字做 8 个 f32 lane，逐边做 min1/min2/符号统计，
工作区一次分配、热路径零分配。输入 8 条长度 `N` 的 LLR，输出 lane-major 比特。

- 与单路 `decode_f32` **逐位一致**：`avx2_matches_scalar_clean`（BG1 z=64）与
  `avx2_matches_scalar_noisy`（BG2 z=32，确定性带噪 LLR）都比对全部 `N` 位
  与收敛标志。
- 批大小固定 8；不是 16 路 i8，也没有做 per-lane 冻结后的消息更新屏蔽。

| 基图 | Z | AVX2 8 路 µs/码字 | 吞吐 | 单路 µs/码字 | 加速 |
|---|---:|---:|---:|---:|---:|
| BG1 | 384 | 96.3 | 271.3 Mbps | 478.7 | 5.0× |
| BG2 | 384 | 61.1 | 326.9 Mbps | 210.0 | 3.4× |

一批 8 条的墙钟是 770 µs（BG1），比单条 484 µs 更慢；**批降的是摊薄成本，
不是单块延迟**。工作区约 5 MB（post + msgs f32），超出 L2，继续加 lane 会被
内存带宽吃掉。原始读数 `docs/results-m1-nr-batch.txt`。

### C ABI

协议版本 4 新增：

```c
typedef struct WaveNrBatch WaveNrBatch;
WaveNrBatch *wave_nr_batch_new(uint32_t bg, uint32_t z);
void wave_nr_batch_free(WaveNrBatch *handle);
size_t wave_nr_batch_n(const WaveNrBatch *handle);
size_t wave_nr_batch_k(const WaveNrBatch *handle);
int32_t wave_nr_batch_decode_f32(WaveNrBatch *handle,
                                 const float *llr, uint8_t *out,
                                 uint32_t iters, uint8_t *converged);
int32_t wave_nr_batch_decode_i8(WaveNrBatch *handle,
                                const int8_t *llr, uint8_t *out,
                                uint32_t iters, uint8_t *converged);
```

`llr`/`out` 都是 `8 * N`，按 `b * N + v` 排；返回 1 整批收敛、0 有码字未收敛。
DLL 已用 objdump 核对导出。`wave_hw.dll` 在 `F:\cargo-target-wave6g\release\`。

### 16 路 i8

8 路 f32 的墙钟主要花在 4 字节消息的读写上。改成 16 路：后验 i16、
消息 i8、归一化 0.8 用 `pmulhrsw`（常数 26214，避免 i16 乘法溢出）。
单路参考是 `NrCode::decode_i8`，与 AVX2 在 BG1 z=64 干净输入、BG2 z=32
带噪输入上逐位一致；后验夹 ±2048、消息夹 ±127。

| 基图 | Z | f32 8 路 | i8 16 路 | i8 相对 f32 |
|---|---:|---:|---:|---:|
| BG1 | 384 | 96.3 µs/cw，271 Mbps | 75.3 µs/cw，347 Mbps | 1.28× |
| BG2 | 384 | 61.1 µs/cw，327 Mbps | 39.8 µs/cw，502 Mbps | 1.54× |

相对各自的标量参考：i8 16 路是 BG1 5.3×、BG2 6.7×。一批 16 条的墙钟
1.21 ms（BG1），仍慢于单条标量 i8 的 397 µs——批只降摊薄成本。
单批内存约 2.0 MB 消息 + 102 KB 后验。原始读数
`docs/results-m1-nr-i8.txt`。

**量化是硬约束，不是可选项**：直接把 f32 LLR 四舍五入成 i8，1 dB 时
LLR 幅度只有约 ±2，BG1 BER 仍为 1.9e-1（f32 已是 0）。按 8× 缩放并加
0.8 归一化后，1 dB 两者同为 0；0.5 dB 上 BG2 的 i8 是 1.6e-4 /
FER 2%，f32 是 0。读数 `docs/results-m1-nr-ber-i8.txt`。C ABI 只收
已缩放好的 i8，缩放责任在调用方。

## 未做 / 边界

- **`Ncb` 是显式参数，不自动从 TBS_LBRM 推导**：没有高层 HARQ 软缓冲公式，
  也没有多 RV 的软合并；只实现了带 filler 跳过的循环缓冲形状。
- **没有做 TB CRC24A 的添加**：分段器输入是已经带 TB CRC 的块；`C=1` 时也
  没有块级 CRC，此时只能靠上游 TB CRC 兜底。
- **BG2 的 Kb 门槛按 192/560/640 硬编码**：覆盖 6/8/9/10 四档，但没有做参数化的
  自定义截断；BG1 按标准固定 22。
- 解码器单路仍是标量；AVX2 有 8 路 f32 和 16 路 i8 批解码，但没有消息级
  per-lane 冻结掩码。
- Polar 在 `crates/wave-fec/src/polar.rs`，见 `docs/M1-polar.md`。
