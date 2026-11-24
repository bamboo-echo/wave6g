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
- **`-C target-cpu=native` 没有帮助**：f32 batch8 掉到 57 Mbps，i8 batch16 108 Mbps；自动向量化在本机上不稳定，下一步要手写 AVX2 内核才谈得上确定收益。
- 当前加速是**批处理 + 编译器自动向量化**，不是手写 SIMD；不宣称达到「高性能」目标。
- 本机 16 GB 内存、页面文件在 E:，release 构建需 `CARGO_BUILD_JOBS=1` 且关 debuginfo，读数会受此影响。

## 复算

```powershell
cd D:\KF\wave6g
$env:CARGO_TARGET_DIR='F:\cargo-target-wave6g'
cargo run --release -p wave-bench -- ldpc
```

原始读数：`docs/results-m1-batch-1.txt` … `-3.txt`。
