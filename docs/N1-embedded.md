# N1 嵌入式切片：no_std QC-LDPC 编码器

> 状态：已完成整数编码器切片（2026-12-02）。
> 基线：`wave6g@28fc5a1`，工作区新增未提交改动。
> 关联：[硬件端计划书](../../../硬件端计划书.md) 的 N1 节。

## 1. 结论

`wave-fec` 新增 `qc_enc` 模块：**`no_std`、零堆分配、无全局状态**的
QC-LDPC（Z=32、4×8、码率 1/2）编码 + 校验内核。

- `cargo check -p wave-fec --no-default-features --target thumbv7em-none-eabihf` 通过；
- 默认 std 下 73 个 `wave-fec` 单测全过，其中新增 2 个：与 `qc::encode` 逐位一致、
  单比特翻转能被校验器抓到；`wave6g` 全量 **162 passed / 0 failed**（原 160 + 新增 2）；
- QEMU `netduinoplus2` 裸机实测：`text=11,188 B`、`bss=392 B`，输出
  `syndrome=true single_bit_detected=true`，PASS。

## 2. 改了什么

| 文件 | 改动 |
|---|---|
| `crates/wave-fec/Cargo.toml` | 新增 `default = ["std"]` / `std` feature |
| `crates/wave-fec/src/lib.rs` | `#![cfg_attr(not(feature="std"), no_std)]`；`qc`/`crc`/`nr`/`polar`/`nr_segment` 全部 `cfg(feature="std")`；`qc_enc` 始终编译 |
| `crates/wave-fec/src/qc_enc.rs`（新） | `encode_into(&[u8], &mut [u8])`、`syndrome_ok(&[u8])`，只用栈上 `[u8; 32]` |
| `firmware/qemu-fec/`（新，独立 workspace） | Cortex-M4 裸机：128 位信息 → 256 位码字 → 校验 → 翻位检测 |

编码仍是原结构：`p0 = H_u0·u`，`p1 = H_u1·u + p0`……没有通用高斯消元；
校验按 `H` 行现算，不建 `Vec<Vec<usize>>` 表。

## 3. 读数

```text
$ cargo check -p wave-fec --no-default-features --target thumbv7em-none-eabihf
    Finished `dev` profile ... target(s)

$ cargo test -p wave-fec --lib
running 73 tests
test qc_enc::tests::detects_single_bit_flip ... ok
test qc_enc::tests::matches_std_encoder_and_syndrome ... ok
test result: ok. 73 passed; 0 failed

$ qemu-system-arm -M netduinoplus2 -semihosting -kernel .../qemu-fec -nographic
qemu-fec: k=128 n=256 syndrome=true single_bit_detected=true
qemu-fec: PASS
```

`size`：`text 11188 / data 0 / bss 392`。

## 4. 为什么只切了编码器

`wave6g` 的其余部分要进 `no_std`，卡在浮点超越函数和全局堆：

| 位置 | 依赖 | 影响 |
|---|---|---|
`wave-core/src/fft.rs` | `f32::cos/sin`（算旋转因子） | FFT/OFDM 不能直接 no_std |
`wave-core/src/pulse.rs` | `powi/sin` | rRC 抽头不能直接 no_std |
`wave-core/src/channel.rs` | `ln/sqrt` | AWGN 不能直接 no_std |
`wave-ofdm` | `sqrt` 归一化 | 同上 |
`wave-fec/src/qc.rs` | `OnceLock<Vec<Vec<usize>>>` | 解码器有全局堆状态 |
`wave-fec/src/nr.rs` | `Vec<Vec<f32>>` / `Vec<Vec<i8>>` | 解码消息需要堆 |
`wave-fec/src/polar.rs` | `exp/ln_1p` | 极化码软信息需要 libm |

仓库硬约束是**零外部依赖**，所以不能直接加 `libm` crate。N1-b 有两条路：

1. **自带 `wave-libm`**：把 `sin/cos/sqrt/exp/ln` 的定点或 CORDIC 实现收进仓库，
   只给 `no_std` feature 用；工作量大但守住零依赖。
2. **改 feature 契约**：`no_std` 构建允许可选 `libm`，`std` 构建零依赖；
   需要你确认是否破坏「零外部依赖」的仓库原则。

在这条决策之前，N1 先把**整数、无浮点**的部分做完：编码器（已完成）、CRC、
以及解码器的静态 scratch 版本。

## 5. 复算

```bash
cd wave6g
cargo check -p wave-fec --no-default-features --target thumbv7em-none-eabihf
cargo test -p wave-fec --lib

cd firmware/qemu-fec
cargo build --release
qemu-system-arm -M netduinoplus2 -semihosting \
  -kernel target/thumbv7em-none-eabihf/release/qemu-fec -nographic
```

## 6. N1-b 待办

- `crc.rs` 去 `Vec`：`append_crc*` 改 `*_into`，保留原 API 作 std 包装；
- 解码器静态 scratch：把 `Vec<Vec<f32>>` 改成调用方给的 `&mut [f32]` + 行偏移表；
- `qc.rs` 的 `OnceLock` 换成编译期常量行表（`&'static [&'static [usize]]`）；
- 选定 libm 方案后，FFT/rRC/OFDM 逐个进 no_std；
- QEMU 上跑一次完整 LDPC 编解码 BER 点。
