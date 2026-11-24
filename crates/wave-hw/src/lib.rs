//! 硬件加速边界：C ABI + 块流式接口。
//!
//! 这里不假装已经有 FPGA 比特流。它提供的是**能接 HLS/RTL 协同仿真的形状**：
//!
//! * 定长、无分配、无异常穿过边界；
//! * 输入输出都是裸块（`*const u8` / `*mut u8` / `*const i8`），没有 `Vec`；
//! * 定点 LLR 路径（i8）与浮点路径并列，硬件侧可以先对定点那条。
//!
//! 真正的吞吐读数在 `wave-bench` 里，CPU 侧；FPGA 侧只承诺接口一致性，
//! 不承诺板卡读数。

#![allow(unsafe_code)]

use std::panic::{AssertUnwindSafe, catch_unwind};

use wave_fec::{K, N, decode_f32, decode_i8, encode};

/// 协议版本。
pub const VERSION: u32 = 1;
/// 后端标识：0 = 标量。
pub const BACKEND_SCALAR: u32 = 0;

/// 版本号，给宿主做兼容检查。
#[unsafe(no_mangle)]
pub const extern "C" fn wave_version() -> u32 {
    VERSION
}

/// 当前编译进来的后端。
#[unsafe(no_mangle)]
pub const extern "C" fn wave_backend() -> u32 {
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

#[cfg(test)]
mod tests {
    use super::*;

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
