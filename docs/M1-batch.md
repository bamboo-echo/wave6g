# M1-a：批处理解码（B=8/16/32）

目标：在不改协议、不改码字的前提下，把多条码字并排解码，摊薄每码字的循环与校验开销，为后续显式 SIMD / FPGA 流式接口打底。

## 做法

- 后验按 `post[v * B + b]`（变量 × 批）、消息按 `msgs[r][e * B + b]`（边 × 批）交错存放，内层循环沿批维连续。
- 一批码字共享同一份 `H` 行遍历；min1/min2/符号统计按批并行。
- 每轮对未收敛的码字单独做硬判与校验，全部收敛即提前退出。
- 新增 API：`wave_fec::decode_batch_f32(&[Vec<f32>], iters)`、`decode_batch_i8(&[Vec<i8>], iters)`。

## 正确性

两条测试（`wave-fec` 内）：

- `batch_matches_single_bit_exact`：8 条随机码字，i8 批解码与逐条 `decode_i8` 输出逐位一致，信息位还原。
- `batch_f32_matches_single_on_noise`：6 条带噪码字，f32 批解码与逐条 `decode_f32` 逐位一致。

## 读数（release，3 次，取中位）

| 路径 | 单路 Mbps | 批 Mbps | 加速比 |
|---|---:|---:|---:|
| f32 batch8 | 59.8 | 116.2 | 1.94× |
| f32 batch16 | 59.8 | 82.6 | 1.38× |
| i8 batch8 | 56.8 | 94.7 | 1.67× |
| i8 batch16 | 56.8 | 104.0 | 1.83× |
| i8 batch32 | 56.8 | 105.9 | 1.86× |

单次最好值 f32 batch8 118.2 Mbps；三次最差 111.3。

## 负结果与边界

- **f32 batch16 反而更慢**（82 Mbps）：批再大，`post`/`msgs` 工作集与寄存器压力上升，收益被吃掉。批大小不是越大越好。
- **i8 batch32 波动大**（69–110 Mbps）：本机内存/页面文件紧张，大工作集读数不稳，不作为推荐配置。
- **`-C target-cpu=native` 没有帮助**：f32 batch8 掉到 57 Mbps，i8 batch16 108 Mbps；自动向量化在本机上不稳定，所以另做了显式 AVX2 内核。

## AVX2 内核（`wave-simd`）

- 只处理批 16：后验 i16 用 256 位寄存器装 16 条码字，消息 i8 加宽到 i16。
- min1/min2/idx1/负号统计全部用 `cmpgt`/`blendv`/`min` 掩码运算，没有逐边分支。
- 运行时 `is_x86_feature_detected!("avx2")`；不可用或批不是 16 时退回标量批解码。
- 三条测试：干净码字、带噪码字（±10±4）、不收敛垃圾 LLR（强制 20 轮），都与标量批解码**逐位一致**，迭代数也一致。

读数（release，3 次）：

| 场景 | µs/码字 | Mbps | 相对单路 |
|---|---:|---:|---:|
| 干净 1 轮收敛（每次新建工作区） | 0.64–0.69 | 372–399 | 6.5–8.1× |
| 干净 1 轮收敛（复用 scratch） | **0.408–0.410** | **约 625** | **约 10.5×** |
| 垃圾 LLR 强制 20 轮 | 2.85–3.22 | 79–90 | — |

## 零分配 scratch

`wave_fec::BatchScratch::new(B)` 一次分配；`decode_i8(&llrs, iters)` 只写既有缓冲，返回借用视图 `BatchOutcome`（`bits_of(b)`、`converged`、`iterations`），不再复制判决比特。
`wave_simd::Avx2Scratch::new()` 同理，固定 16 路。

交替 A/B（同一进程、干净码字、5 轮，3 次进程）：

| 路径 | µs/码字 |
|---|---:|
| 每次新建（分配 + 复制结果） | 0.653–0.672（一次异常 1.43） |
| 复用 scratch | 0.408–0.419 |

差距约 **0.25 µs/码字（38%）**；分配路径的 1.43 异常说明 allocator/系统噪声会直接进尾延迟，复用路径没有这个口子。

**延迟边界**：16 路批的墙钟，复用路径约 `16 × 0.41 ≈ 6.6 µs`，分配路径约 10.6 µs；单路解码仍是 4.5 µs。批处理提高吞吐、降低摊薄成本；只有一块要解时，等批反而更慢。低延迟场景应走单路或小批，并用早停砍迭代。

## C ABI 批句柄

`wave-fec::BatchScratch::decode_i8_flat(&[i8], iters)` 按 `b * N + v` 接收扁平 LLR，不构造 `Vec<Vec<i8>>`。

`wave-hw` 导出（头文件 `crates/wave-hw/include/wave.h`）：

| 函数 | 说明 |
|---|---|
| `wave_batch_new(batch)` | 创建不透明句柄；批 16 且 CPU 支持 AVX2 时选 AVX2，否则标量 |
| `wave_batch_free(handle)` | 释放；空指针安全 |
| `wave_batch_size(handle)` | 批大小；空指针返回 0 |
| `wave_batch_backend(handle)` | 实际后端：0 标量 / 1 AVX2 |
| `wave_batch_decode_i8(handle, llr, out, iters, converged)` | 扁平 LLR 解码，热路径零分配；返回 0 / -1 / -2 |

协议版本升到 3。实测（Rust 测试）：

- 4 路批走标量，全部收敛、信息位还原；
- 16 路批在本机走 AVX2（`wave_batch_backend == 1`），全部收敛、信息位还原；
- `wave_backend` 报本进程 AVX2 是否可用；单路解码仍走标量。

DLL 导出已用 `objdump -p` 核对，包含 `wave_batch_backend`。FPGA 比特流仍未做；C 侧目前只有 CPU 内核。

## 复算

```powershell
cd D:\KF\wave6g
$env:CARGO_TARGET_DIR='F:\cargo-target-wave6g'
cargo run --release -p wave-bench -- scratch   # 分配 vs 复用 A/B
cargo run --release -p wave-bench -- ldpc
```

原始读数：`docs/results-m1-batch-1.txt` … `-3.txt`（标量批）、`docs/results-m1-avx2-1.txt` … `-3.txt`（AVX2）、`docs/results-m1-scratch-ab-1.txt` … `-3.txt`（交替 A/B）。
