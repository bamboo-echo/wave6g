//! 硬件加速边界：C ABI + 块流式接口。
//!
//! 这里不假装已经有 FPGA 比特流。它提供的是**能接 HLS/RTL 协同仿真的形状**：
//!
//! * 定长、无分配、无异常穿过边界；
//! * 单路裸块接口之外，还有 `wave_batch_*` 不透明句柄：创建时分配一次，
//!   之后按 `b * N + v` 的扁平 LLR 解码，热路径不再分配；
//! * 输入输出都是裸块（`*const u8` / `*mut u8` / `*const i8`），没有 `Vec`；
//! * 定点 LLR 路径（i8）与浮点路径并列，硬件侧可以先对定点那条。
//!
//! 真正的吞吐读数在 `wave-bench` 里，CPU 侧；FPGA 侧只承诺接口一致性，
//! 不承诺板卡读数。

#![allow(unsafe_code)]

use std::panic::{AssertUnwindSafe, catch_unwind};

use wave_fec::{BatchScratch, K, N, decode_f32, decode_i8, encode};

/// 协议版本。
pub const VERSION: u32 = 2;
/// 后端标识：0 = 标量。
pub const BACKEND_SCALAR: u32 = 0;

/// 版本号，给宿主做兼容检查。
#[unsafe(no_mangle)]
pub const extern "C" fn wave_version() -> u32 {
    VERSION
}

/// 当前编译进来的后端。
#[unsafe(no_mangle)]
pub extern "C" fn wave_backend() -> u32 {
    BACKEND_SCALAR
}

/// 信息位长度。
#[unsafe(no_mangle)]
pub const extern "C" fn wave_ldpc_k() -> usize {
    K
}

/// 码长。
#[unsafe(no_mangle)]
pub const extern "C" fn wave_ldpc_n() -> usize {
    N
}

/// 编码：`input` 指向 `K` 字节，`out` 指向 `N` 字节。
///
/// 返回 0 成功，负数为错误（-1 panic、-2 空指针）。
///
/// # Safety
///
/// 调用方必须保证两个指针有效且长度足够，且在调用期间不被并发释放。
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_ldpc_encode(input: *const u8, out: *mut u8) -> i32 {
    if input.is_null() || out.is_null() {
        return -2;
    }
    catch_unwind(AssertUnwindSafe(|| {
        // SAFETY: 调用方按契约保证指针与长度有效。
        let bits = unsafe { std::slice::from_raw_parts(input, K) };
        let codeword = encode(bits);
        // SAFETY: 同上，`out` 至少 N 字节。
        unsafe { std::ptr::copy_nonoverlapping(codeword.as_ptr(), out, N) };
        0
    }))
    .unwrap_or(-1)
}

/// 浮点 LLR 解码：`llr` 指向 `N` 个 `f32`，`out` 指向 `N` 字节硬判决。
///
/// 返回 1 收敛、0 未收敛、负数为错误。
///
/// # Safety
///
/// 指针必须有效，`llr` 至少 `N` 个元素，`out` 至少 `N` 字节。
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_ldpc_decode_f32(
    llr: *const f32,
    out: *mut u8,
    iters: u32,
) -> i32 {
    if llr.is_null() || out.is_null() {
        return -2;
    }
    catch_unwind(AssertUnwindSafe(|| {
        // SAFETY: 调用方按契约保证指针与长度有效。
        let values = unsafe { std::slice::from_raw_parts(llr, N) };
        let result = decode_f32(values, iters as usize);
        // SAFETY: 同上。
        unsafe { std::ptr::copy_nonoverlapping(result.bits.as_ptr(), out, N) };
        i32::from(result.converged)
    }))
    .unwrap_or(-1)
}

/// 定点 LLR 解码：`llr` 指向 `N` 个 `i8`，其余同浮点路径。
///
/// # Safety
///
/// 指针必须有效，`llr` 至少 `N` 个元素，`out` 至少 `N` 字节。
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_ldpc_decode_i8(llr: *const i8, out: *mut u8, iters: u32) -> i32 {
    if llr.is_null() || out.is_null() {
        return -2;
    }
    catch_unwind(AssertUnwindSafe(|| {
        // SAFETY: 调用方按契约保证指针与长度有效。
        let values = unsafe { std::slice::from_raw_parts(llr, N) };
        let result = decode_i8(values, iters as usize);
        // SAFETY: 同上。
        unsafe { std::ptr::copy_nonoverlapping(result.bits.as_ptr(), out, N) };
        i32::from(result.converged)
    }))
    .unwrap_or(-1)
}

/// 不透明批解码句柄：内部是一份可复用的 [`BatchScratch`]。
///
/// 句柄创建时分配一次；`wave_batch_decode_i8` 热路径不再分配。
pub struct WaveBatch {
    inner: BatchScratch,
}

/// 创建 `batch` 路批解码句柄；失败返回空指针。
///
/// 句柄用完必须交给 `wave_batch_free`。
#[unsafe(no_mangle)]
pub extern "C" fn wave_batch_new(batch: u32) -> *mut WaveBatch {
    if batch == 0 {
        return std::ptr::null_mut();
    }
    catch_unwind(AssertUnwindSafe(|| {
        #[allow(clippy::cast_possible_truncation)]
        let inner = BatchScratch::new(batch as usize);
        Box::into_raw(Box::new(WaveBatch { inner }))
    }))
    .unwrap_or(std::ptr::null_mut())
}

/// 释放批解码句柄；空指针安全。
///
/// # Safety
///
/// `handle` 必须是 `wave_batch_new` 返回且尚未释放的指针。
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_batch_free(handle: *mut WaveBatch) {
    if !handle.is_null() {
        // SAFETY: 调用方保证指针来自 wave_batch_new 且只释放一次。
        drop(unsafe { Box::from_raw(handle) });
    }
}

/// 句柄的批大小；空指针返回 0。
///
/// # Safety
///
/// `handle` 必须有效或为空。
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_batch_size(handle: *const WaveBatch) -> u32 {
    if handle.is_null() {
        return 0;
    }
    // SAFETY: 调用方保证指针有效。
    #[allow(clippy::cast_possible_truncation)]
    unsafe {
        (*handle).inner.batch() as u32
    }
}

/// 批解码：`llr` 指向 `batch * N` 个 i8（按 `b * N + v` 排），
/// `out` 指向 `batch * N` 字节硬判决，`converged` 可为空或指向 `batch` 字节。
///
/// 返回 0 成功；-1 panic；-2 空指针。
///
/// # Safety
///
/// `handle` 必须来自 `wave_batch_new`；`llr`、`out` 长度至少 `batch * N`，
/// `converged` 要么为空，要么至少 `batch` 字节；调用期间不得并发释放句柄。
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wave_batch_decode_i8(
    handle: *mut WaveBatch,
    llr: *const i8,
    out: *mut u8,
    iters: u32,
    converged: *mut u8,
) -> i32 {
    if handle.is_null() || llr.is_null() || out.is_null() {
        return -2;
    }
    catch_unwind(AssertUnwindSafe(|| {
        // SAFETY: 调用方按契约保证句柄与缓冲区有效。
        let batch = unsafe { (*handle).inner.batch() };
        let total = batch * N;
        // SAFETY: 同上，`llr` 至少 total 个 i8。
        let values = unsafe { std::slice::from_raw_parts(llr, total) };
        let outcome = unsafe { (*handle).inner.decode_i8_flat(values, iters as usize) };
        // SAFETY: `out` 至少 total 字节。
        unsafe { std::ptr::copy_nonoverlapping(outcome.bits.as_ptr(), out, total) };
        if !converged.is_null() {
            for b in 0..batch {
                // SAFETY: 调用方保证 converged 至少 batch 字节。
                unsafe {
                    *converged.add(b) = u8::from(outcome.converged[b]);
                }
            }
        }
        0
    }))
    .unwrap_or(-1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn batch_ffi_roundtrip() {
        let batch = 4usize;
        let mut infos = Vec::with_capacity(batch);
        let mut flat = vec![0i8; batch * N];
        for b in 0..batch {
            let info: Vec<u8> = (0..K).map(|i| u8::from((i + b) % 3 == 0)).collect();
            let cw = encode(&info);
            for v in 0..N {
                flat[b * N + v] = if cw[v] == 0 { 14 } else { -14 };
            }
            infos.push(info);
        }

        // SAFETY: 参数长度按契约给足；句柄由 wave_batch_new 创建。
        unsafe {
            let handle = wave_batch_new(batch as u32);
            assert!(!handle.is_null());
            assert_eq!(wave_batch_size(handle), batch as u32);

            let mut out = vec![0u8; batch * N];
            let mut converged = vec![0u8; batch];
            let rc = wave_batch_decode_i8(
                handle,
                flat.as_ptr(),
                out.as_mut_ptr(),
                20,
                converged.as_mut_ptr(),
            );
            assert_eq!(rc, 0);
            for b in 0..batch {
                assert_eq!(converged[b], 1, "第 {b} 条未收敛");
                assert_eq!(&out[b * N..b * N + K], &infos[b][..]);
            }
            wave_batch_free(handle);
        }
    }

    #[test]
    fn ffi_roundtrip() {
        let mut info = [0u8; K];
        for (i, bit) in info.iter_mut().enumerate() {
            *bit = u8::from(i % 3 == 0);
        }
        let mut codeword = [0u8; N];
        // SAFETY: 数组长度满足契约。
        let rc = unsafe { wave_ldpc_encode(info.as_ptr(), codeword.as_mut_ptr()) };
        assert_eq!(rc, 0);

        let llr: Vec<f32> = codeword
            .iter()
            .map(|&bit| if bit == 0 { 8.0 } else { -8.0 })
            .collect();
        let mut decoded = [0u8; N];
        // SAFETY: 数组长度满足契约。
        let rc = unsafe {
            wave_ldpc_decode_f32(llr.as_ptr(), decoded.as_mut_ptr(), 20)
        };
        assert_eq!(rc, 1);
        assert_eq!(&decoded[..K], &info[..]);
    }

    #[test]
    fn null_is_rejected() {
        // SAFETY: 传空指针就是这条路径要拒绝的输入。
        let rc = unsafe { wave_ldpc_encode(std::ptr::null(), std::ptr::null_mut()) };
        assert_eq!(rc, -2);
    }
}
