# wave6g

面向 6G 候选技术的最小切片仓：**信道编码**（QC-LDPC）与**超奈奎斯特波形**（FTN）。
目标不是先铺一堆空 crate，而是让每个模块都有能判红的判据和可复算读数。

## 现在有什么

| crate | 内容 | 状态 |
|---|---|---|
| `wave-core` | 复数、rRC 脉冲、AWGN（splitmix64 可复现）、基 2 FFT | 6 测试 |
| `wave-fec` | QC-LDPC（Z=32、4×8 块、码率 1/2）编码 + 分层归一化 min-sum；f32 与 i8 两条路径，支持 8/16/32 路批解码 | 6 测试 + 实测曲线 |
| `wave-ftn` | FTN rRC 成型、ISI 自相关、匹配相关、三级判决消除、BER/SE | 3 测试 + 实测曲线 |
| `wave-hw` | C ABI（定长、无分配、无异常穿越）+ i8 定点路径 | 2 测试 |
| `wave-bench` | 吞吐与 BER/SE 的 CSV 读数 | — |

**没有做**：5G NR 38.212 的 BG1/BG2 表与官方向量、Polar、OFDM/OTFS、SIMD/GPU 内核、
真实 FPGA 比特流。见 `docs/M0.md` 的"未达标"。

## 读数（同机，release）

LDPC（N=256、K=128）：

```text
encode      0.39 µs/cw   648.4 Mbps
decode f32  4.81 µs/cw    53.2 Mbps
decode i8   4.78 µs/cw    53.5 Mbps
```

M1-a 批处理（3 次取中位）：f32 batch8 116.2 Mbps（1.94×）、i8 batch16 104.0 Mbps（1.83×）。
批不是越大越好：f32 batch16 掉到 82.6，i8 batch32 读数不稳；`target-cpu=native` 无收益。
详见 `docs/M1-batch.md`。这是**批处理 + 编译器自动向量化**，还不是手写 SIMD。

| Eb/N0 | BER | FER（40 码字） |
|---:|---:|---:|
| 2 dB | 7.6e-3 | 0.250 |
| 3 dB | 2.0e-4 | 0.025 |
| 4 dB | 0 | 0 |

FTN（QPSK、rRC β=0.3、512 符号 ×10 次）：

| τ | 频谱效率 | 4 dB | 6 dB | 8 dB | 10 dB |
|---:|---:|---:|---:|---:|---:|
| 1.0 | 2.000 bit/T | 1.49e-2 | 1.86e-3 | 7.8e-4 | 0 |
| 0.8 | 2.500 bit/T | 1.81e-2 | 3.61e-3 | 1.27e-3 | 1.0e-4 |
| 0.7 | 2.857 bit/T | 5.17e-2 | 3.18e-2 | 2.40e-2 | 2.30e-2 |

τ=0.8 比 Nyquist 多 25% 符号率，BER 代价约 0.3–0.6 dB；τ=0.7 出现错误平台，
这套三级判决消除到不了，需要 MLSE/BCJR 或更强检测。**这是负结果，不粉饰。**

## 跑

```powershell
$env:RUSTC_WRAPPER=''; $env:PATH='C:\msys64\mingw64\bin;'+$env:PATH
$env:CARGO_BUILD_JOBS='1'; $env:CARGO_INCREMENTAL='0'
$env:CARGO_TARGET_DIR='F:\cargo-target-wave6g'

cargo test --workspace
cargo run --release -p wave-bench -- all
```

（单作业是为了绕开本机页面文件不足；正常机器可去掉。）

## 设计判断

1. **先标准、后新候选**：5G NR 有官方向量可对拍，FTN 没有；先用 LDPC 把
   "编码满足校验、解码收敛、BER 单调"钉死，再谈新波形。
2. **解码器按 batch 设计**：单码字 min-sum 全是 `min1/min2` 分支，喂不满 SIMD；
   M1-a 已把 8/16 路码字并排（约 1.8–1.9×），下一步才是手写 AVX2 内核。
3. **C ABI 只承诺形状**：定长、无分配、i8 LLR、无 panic 穿边界；不承诺板卡读数。
4. **三值不硬塞**：K3 只在判决/擦除层有意义，主链路仍是 GF(2)，否则失去可比性。
