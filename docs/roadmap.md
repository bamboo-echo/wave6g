# wave6g 路线图

> 快照：2026-12-01，`master`，HEAD `31cdac3`。全仓 160 个测试通过。
> 这份路线图只把**仓库里已有代码、测试和可复算读数**算作完成；待办项是判据，
> 不是结果。零外部依赖、CPU 侧可复算仍是硬约束。

## 目标

做一个能判红、能复算的 6G 候选技术最小切片仓：

- 标准侧先把 38.212 LDPC/Polar、38.211/38.212 速率匹配、CP-OFDM/QAM/导频做对；
- 候选侧再看 FTN 这类没有官方向量的波形，并保留负结果；
- 每条结论要有测试、CSV 或文档，不用“看起来能跑”代替证据。

## 阶段状态

| 阶段 | 状态 | 主要内容 | 证据 |
|---|---|---|---|
| M0 | 完成 | 自造 4×8 QC-LDPC、f32/i8、FTN rRC 与三级判决消除、C ABI 形状 | `docs/M0.md`、`docs/results-m0*.txt` |
| M1-a | 完成 | 标量批处理、AVX2 16 路 i8、C 批句柄 | `docs/M1-batch.md`、`docs/results-m1-batch*.txt` |
| M1 标准 LDPC | 完成 | 38.212 BG1/BG2、8 个 lifting 集、BG2 Kb=6/8/9/10、分层 min-sum、速率匹配/软解、分段/CRC24B/filler | `docs/M1-nr.md`、`docs/results-m1-nr*.txt` |
| M1 Polar | 完成 | 38.212 Polar、SC/SCL/CA-SCL、CRC6/11/16/24A、PC、iil、BIL、rate-0 fast-SCL | `docs/M1-polar.md`、`docs/results-m1-polar*.txt` |
| M1 OFDM | 完成 | CP-OFDM、QPSK/16QAM/64QAM、max-log、comb 导频、DFT 插值、MMSE | `docs/M1-ofdm.md`、`docs/results-m1-ofdm*.txt` |
| P0 端到端 | 完成 | TB CRC24A → 分段/CRC24B → LDPC → RM → QAM → OFDM → 软解 → CRC 回读 | `docs/M1-nr-e2e.md`、`docs/results-m1-nr-e2e.txt` |
| P1 规范补全 | 完成 | 第三方向量、filler 位置、显式 `Ncb`、`k0` 缩放 | `docs/M1-nr.md` |
| P2 逐块审计 | 完成 | `RxResult.blocks`、逐块 LDPC/CRC24B/净荷 BER、多块 BLER | `docs/M1-nr-e2e.md`、`docs/results-m1-nr-e2e-blocks.txt` |
| P2 HARQ/LBRM | 完成 | `LbrmNcb`、`HarqBuffer`、IR/Chase 读数、`Link::new_lbrm` | `docs/M1-nr.md`、`docs/results-m1-nr-harq.txt` |
| P3 Polar 规范 | 完成 | CRC6/16、PC 位、iil、上行三角交织、rate-0 fast-SCL | `docs/M1-polar.md`、`docs/results-m1-polar-list-fast.txt` |
| P3 测试矩阵 | 完成 | 93→152 的边界/组合/属性加固，再加 #11/#12 到 160 | `docs/testing-matrix.md` |
| P3 FTN 软检测 | **待办** | 打破 `τ=0.7` 的 2–5% 错误平台 | 当前只有负结果，见 `README.md`/`docs/M0.md` |

当前测试分布：`wave-core` 18、`wave-fec` 71、`wave-ftn` 9、`wave-ofdm` 31、
`wave-link` 11、`wave-hw` 9、`wave-simd` 11，合计 **160**。

## 已完成能力的关键读数

| 项 | 读数 | 文档 |
|---|---|---|
| 自造 LDPC | 编码 648.4 Mbps、f32 解码 53.2 Mbps、i8 53.5 Mbps | `docs/M0.md` |
| 38.212 BG1 | z=384 编码 135.7 Mbps、f32 解码 54.0 Mbps | `docs/M1-nr.md` |
| 38.212 BG2 | z=384 编码 107.1 Mbps、f32 解码 70.2 Mbps | `docs/M1-nr.md` |
| P0 AWGN | A=476、Eb/N0 1.37 dB 时 BLER 0.14；3.37 dB 起 0/200 | `docs/M1-nr-e2e.md` |
| P2 多块 | A=9000、C=2、Es/N0 2.5 dB 帧 BLER 0.20；2.75 dB 起 0/200 | `docs/results-m1-nr-e2e-blocks.txt` |
| P2 HARQ-IR | 1 dB 时 IR 第 2 轮 0/200，Chase 0.740；2 dB 起两者都归零 | `docs/results-m1-nr-harq.txt` |
| Polar | (100,512) 编码 77.8 Mbps，SC 16.9 µs/码字 | `docs/M1-polar.md` |
| FTN τ=0.8 | 2.5 bit/T，10 dB BER 1.0e-4 | `docs/M0.md` |
| FTN τ=0.7 | 2.857 bit/T，10 dB BER 2.3e-2，错误平台 | `docs/M0.md` |

这些读数是同机 release 的历史快照，不是跨机器承诺；复算命令见各文档。

## 待办优先级

### 优先级 1：FTN 软检测打破 `τ=0.7` 平台（#13）

**现状**：三级判决消除在 `τ=0.7`、10 dB 仍为 `2.30e-2`；线性 MMSE FIR 也失败，
残留 0.3 量级，已删除。`τ=0.7` 不是“再调一个参数”能解决的。

**判据**：
- 在 512 符号 ×10 次、rRC β=0.3 的同一配置上比较原始判决、判决消除、BCJR/MLSE；
- 新检测器在 6/8/10 dB 的 BER 必须低于当前平台且随 SNR 下降，不能只报单点；
- 若只在无噪声或高 SNR 有效，记录为局部结果，不写成“打破平台”；
- 至少给出复杂度/状态数，说明它是否可落地。

### 优先级 2a：跨帧链路层 HARQ

**现状**：`HarqBuffer` 只在 FEC 层，`wave-link` 仍是单帧 `receive`；没有 ACK/NACK、
进程号、RV 序列或跨帧软缓冲。

**判据**：
- 新增 `HarqSession`/`Link::receive_harq`，按 TB 维护软缓冲，ACK 后清空；
- C=2、A=9000 链路级 200 帧，IR 与 Chase 在 0–4 dB 有独立 CSV；
- 帧成功要求 TB CRC24A 通过，不能只报码块 CRC24B；
- 保留逐块状态和软合并轮次，失败可审计。

### 优先级 2b：38.214 `TBS_LBRM` 与 `N_soft`

**现状**：`TBS_LBRM` 是调用方显式输入；没有 PRB/MCS/层数/948/1024 量化，
也没有 UE 类别和 `N_soft` 分区。

**判据**：
- 实现 38.214 的 TBS 量化路径，并用已知向量对拍；
- `N_soft`/软缓冲分区有明确边界测试；
- 不把“显式 TBS_LBRM”继续伪装成完整高层 HARQ。

### 优先级 3a：Polar fast 节点与通用早停

**现状**：已有 rate-0 fast-SCL，但 rate-1/REP/SPC、PC 辅助路径剪枝、通用早停未做。

**判据**：
- fast 节点与普通 SCL 逐位一致；
- 给出相对普通 SCL 的墙钟与复杂度读数；
- 补 UCI 全链路 BLER，而不是只报单码字 BER。

### 优先级 3b：OFDM 同步、CFO 与时变信道

**现状**：时不变两径 + comb 导频；没有同步、CFO、相位噪声、时变跟踪。

**判据**：
- 先做可复现的 CFO/定时偏差模型，再报 BER/FER；
- 与 genie 已知信道对比，差距写数值；
- 没有这些模型前不把“导频链路”写成完整接收机。

### 后置 / 暂不做

- OTFS、GPU 内核、真实 FPGA 比特流：当前不做，避免把接口形状冒充板卡读数。
- 外部依赖、管理员权限：不引入；保持零依赖、普通用户可跑。
- 三值逻辑：只放判决/擦除层，主链路仍是 GF(2)，避免失去可比性。

## 验收协议

每个阶段完成必须同时满足：

1. `cargo test --workspace` 全绿，新增测试覆盖边界/反例；
2. 至少一条 `wave-bench` 可复算命令和 CSV，记录配置、种子、帧数；
3. README、模块文档、`docs/testing-matrix.md`、本路线图同步更新；
4. 负结果保留原始读数，不用 0/200 冒充零 BLER；0/200 只报 95% 上界。

## 复算

```powershell
$env:RUSTC_WRAPPER=''
$env:PATH='C:\msys64\mingw64\bin;'+$env:PATH
$env:RUSTFLAGS='-C debuginfo=0 -C link-arg=-Wl,--no-keep-memory -C link-arg=-Wl,--exclude-all-symbols'
$env:CARGO_BUILD_JOBS='1'
$env:CARGO_INCREMENTAL='0'
$env:CARGO_TARGET_DIR='F:\cargo-target-wave6g'

cargo test --workspace
cargo run --release -p wave-bench -- harq
cargo run --release -p wave-bench -- nr_e2e_blocks
```

提交锚点：P0 `96981b9`、Polar 补全 `5ae4db6`、逐块审计 `73d9277`、
HARQ/LBRM `31cdac3`。
