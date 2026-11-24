# M1-c：38.212 Polar

目标：在 LDPC 之外补上控制信道用的 Polar，先做编码、SC 解码和速率匹配的闭环。

## 可靠性序列与选位

- 序列：38.212 表 5.3.1.2-1 的 1024 长 `Q` 序列，转录自 py3gpp；
  `tools/gen_polar_tables.py` 生成 `crates/wave-fec/src/polar_tables.rs`。
- **方向**：`POLAR_SEQ[i]` 是“第 i 个可靠位置对应的信道索引”，越靠后越可靠；
  不是“信道 i 的排名”。第一版读反了方向，与 py3gpp 对拍时 248/512 位不一致，
  已修正。
- 对给定 `n`，过滤出 `Q` 中 `< n` 的信道，取最后 `k` 个作为信息位。

## 编码

`PolarCode::encode`：

1. `u` 全零，信息位填 payload；
2. 做 `log2(n)` 级蝶形：`x[base+j] ^= x[base+j+step]`，即 `x = u * F^{⊗log2(n)}`。

`n` 支持 32..=1024 的 2 的幂。

## 解码

`decode_sc` 是标准 SC：递归 `f`/`g`、冻结位判决为 0、叶子决策写入 `u`，
最后取 `u[info]` 作为 payload。没有 SCL、没有 CRC 辅助、没有 PC 位。

## 速率匹配（38.212 5.4.1）

`PolarCode::rate_match(cw, E)`：

1. 32 子块交织（表 5.4.1.1-1 的置换）；
2. `E >= N`：重复；
3. `E < N` 且 `K/E <= 7/16`：打孔，取交织后尾部 `E` 位；
4. 否则：缩短，取头部 `E` 位。
5. **不做** 5.4.1.3 的码字级三角交织（仅上行使用）。

`rate_recover` 做逆过程：打孔位 LLR=0、缩短位 LLR=+30、重复位累加，再反子块交织。

## 验证

- `encode_known_py3gpp_vectors`：`(k,n)=(100,512)/(64,128)/(256,1024)/(32,64)`
  四组编码码字与 py3gpp **逐位一致**。
- `rate_match_repetition_matches_py3gpp`：三组 `E>=N` 的速率匹配输出逐位一致。
- `rate_match_punctures_or_shortens`：`K/E=1/3` 走打孔、`K/E=1/2` 走缩短，
  边界与公式一致。
- `clean_repetition_roundtrip`：编码→重复速率匹配→LLR 恢复→SC，payload 还原。
- `sc_decodes_clean_codewords`：四组 `(k,n)` 干净码字 SC 全对。
- `info_positions_are_reliable`：信息位排名全部高于冻结位。

## 读数（release，本机）

| k | n | 码率 | 编码 | SC 解码 |
|---:|---:|---:|---:|---:|
| 100 | 512 | 0.195 | 77.8 Mbps | 16.9 µs/码字，30.3 Mbps |
| 256 | 1024 | 0.250 | 101.2 Mbps | 32.6 µs/码字，31.4 Mbps |

第一版 SC 每层都堆分配 `alpha/beta`，43.6/85.9 µs；改成全局 `beta/u` +
栈上 LLR 数组后 16.9/32.6 µs，约 2.6×。原始读数：
`docs/results-m1-polar.txt`（优化前）、`docs/results-m1-polar-opt.txt`（优化后）。
栈上仍是固定 512 长的数组，零化成本还在；这不是 SIMD/迭代解码的极限。

## BER（200 码字，固定种子，SC）

| Eb/N0 | k=100,n=512 | k=256,n=1024 |
|---:|---:|---:|
| 0.0 dB | 1.84e-1 / FER 0.58 | 3.00e-1 / FER 0.80 |
| 0.5 dB | 1.19e-1 / FER 0.39 | 1.72e-1 / FER 0.52 |
| 1.0 dB | 5.69e-2 / FER 0.20 | 5.95e-2 / FER 0.21 |
| 1.5 dB | 1.88e-2 / FER 0.06 | 1.39e-2 / FER 0.06 |
| 2.0 dB | 7.95e-3 / FER 0.03 | 1.72e-3 / FER 0.01 |
| 2.5 dB | 0 / 0 | 0 / 0 |
| 3.0 dB | 0 / 0 | 0 / 0 |

SC 的瀑布明显晚于同码率 LDPC；这不是 Polar 的极限，是 **SC 不是 SCL/CA-SCL**。
原始读数 `docs/results-m1-polar-ber.txt`。

## 未做 / 边界

- **SC 而非 SCL/CA-SCL**：没有列表解码、没有 CRC 辅助判决、没有 PC 位。
- **没有输入交织 `iil`**：38.212 5.3.1.1 的 `Π` 交织只在 K<=164 时用，未实现。
- **没有码字级三角交织**：5.4.1.3 仅上行，未实现。
- 打孔/缩短只按规范公式实现并用内部边界测试，**没有第三方逐位向量**
  （py3gpp 的速率匹配只支持 `E>=N` 重复）。
- `n <= 1024`，未做更大码长的分段。
- 解码器是递归标量实现，未做批量/SIMD。
