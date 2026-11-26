//! 38.212 NR LDPC 的 AVX2 8 路 f32 批解码。
//!
//! 8 条码字作为 8 个 lane，逐边做 min1/min2/符号统计；与单路
//! [`wave_fec::NrCode::decode_f32`] 使用同样的运算顺序，目标是逐位一致。

#![allow(unsafe_code)]

use std::arch::x86_64::{
    __m256, _mm256_add_ps, _mm256_andnot_ps, _mm256_and_si256, _mm256_blendv_ps,
    _mm256_castsi256_ps, _mm256_cmpeq_epi32, _mm256_cmp_ps, _mm256_cvtps_epi32,
    _mm256_loadu_ps, _mm256_min_ps, _mm256_movemask_ps, _mm256_mul_ps, _mm256_set1_epi32,
    _mm256_set1_ps, _mm256_setzero_ps, _mm256_storeu_ps, _mm256_sub_ps, _CMP_EQ_OQ,
    _CMP_LT_OQ,
};
use wave_fec::{BaseGraph, NrCode};

/// 固定批大小。
pub const NR_BATCH: usize = 8;

/// 一次批解码的结果。
pub struct NrOutcome<'a> {
    /// 实际迭代数（整批停止时的轮数）。
    pub iterations: usize,
    /// 每条码字是否收敛。
    pub converged: &'a [bool],
    /// 判决比特，lane-major：`v * 8 + b`。
    pub bits: &'a [u8],
}

impl NrOutcome<'_> {
    /// 取第 `b` 条码字的 `N` 个判决比特。
    ///
    /// # Panics
    ///
    /// `b >= 8` 时 panic。
    #[must_use]
    pub fn bits_of(&self, b: usize) -> Vec<u8> {
        assert!(b < NR_BATCH);
        let n = self.bits.len() / NR_BATCH;
        (0..n).map(|v| self.bits[v * NR_BATCH + b]).collect()
    }
}

/// 可复用的 8 路工作区。
pub struct NrAvx2Scratch {
    code: NrCode,
    post: Vec<f32>,
    msgs: Vec<Vec<f32>>,
    bits: Vec<u8>,
    converged: [bool; NR_BATCH],
    min1: Vec<__m256>,
    min2: Vec<__m256>,
    idx1: Vec<__m256>,
    negatives: Vec<__m256>,
    acc: Vec<u64>,
}

impl NrAvx2Scratch {
    /// 为一个 `(bg, z)` 配置预分配工作区。
    ///
    /// # Panics
    ///
    /// 当前 CPU 没有 AVX2 时 panic。
    #[must_use]
    pub fn new(bg: BaseGraph, z: usize) -> Self {
        assert!(avx2_available(), "当前 CPU 不支持 AVX2");
        let code = NrCode::new(bg, z);
        let n = code.n();
        let zero = unsafe { _mm256_setzero_ps() };
        Self {
            post: vec![0.0f32; n * NR_BATCH],
            msgs: code
                .parity_rows()
                .iter()
                .map(|row| vec![0.0f32; row.len() * z * NR_BATCH])
                .collect(),
            bits: vec![0u8; n * NR_BATCH],
            code,
            converged: [false; NR_BATCH],
            min1: vec![zero; z],
            min2: vec![zero; z],
            idx1: vec![zero; z],
            negatives: vec![zero; z],
            acc: vec![0u64; z],
        }
    }

    /// 码长 `N`。
    #[must_use]
    pub fn n(&self) -> usize {
        self.code.n()
    }

    /// 信息位长度 `K`。
    #[must_use]
    pub fn k(&self) -> usize {
        self.code.k()
    }

    /// 解码 8 条码字；`llrs` 每条长度必须是 `N`。
    ///
    /// # Panics
    ///
    /// `llrs.len() != 8` 或任一条长度不是 `N` 时 panic。
    pub fn decode_f32(&mut self, llrs: &[Vec<f32>], iters: usize) -> NrOutcome<'_> {
        assert_eq!(llrs.len(), NR_BATCH, "AVX2 内核固定批 8");
        let n = self.code.n();
        for llr in llrs {
            assert_eq!(llr.len(), n);
        }
        for (b, llr) in llrs.iter().enumerate() {
            for v in 0..n {
                self.post[v * NR_BATCH + b] = llr[v];
            }
        }
        // SAFETY: `new` 已确认 AVX2 可用，输入长度在本函数已校验，缓冲区按 8 路分配。
        unsafe { self.decode_loaded(iters) }
    }

    /// 扁平入口：`llr` 按 `b * N + v` 存放，长度 `8 * N`。
    ///
    /// # Panics
    ///
    /// `llr.len() != 8 * N` 时 panic。
    pub fn decode_f32_flat(&mut self, llr: &[f32], iters: usize) -> NrOutcome<'_> {
        let n = self.code.n();
        assert_eq!(llr.len(), NR_BATCH * n, "扁平 LLR 长度必须是 8 * N");
        for b in 0..NR_BATCH {
            let src = &llr[b * n..(b + 1) * n];
            for v in 0..n {
                self.post[v * NR_BATCH + b] = src[v];
            }
        }
        // SAFETY: `new` 已确认 AVX2 可用，输入长度已校验。
        unsafe { self.decode_loaded(iters) }
    }

    #[allow(unsafe_op_in_unsafe_fn)]
    #[target_feature(enable = "avx2")]
    unsafe fn decode_loaded(&mut self, iters: usize) -> NrOutcome<'_> {
        let n = self.code.n();
        let z = self.code.z();
        let rows = self.code.parity_rows();
        for row in &mut self.msgs {
            row.fill(0.0);
        }
        self.bits.fill(0);
        self.converged.fill(false);
        let mut used = iters;

        let zero = _mm256_setzero_ps();
        let one = _mm256_set1_ps(1.0);
        let minus_one = _mm256_set1_ps(-1.0);
        let alpha = _mm256_set1_ps(0.8);
        let inf = _mm256_set1_ps(f32::INFINITY);
        let sign_mask = _mm256_set1_ps(-0.0);
        let int_one = _mm256_set1_epi32(1);

        for it in 0..iters {
            for (r, row) in rows.iter().enumerate() {
                for k in 0..z {
                    self.min1[k] = inf;
                    self.min2[k] = inf;
                    self.idx1[k] = zero;
                    self.negatives[k] = zero;
                }

                let mrow = &self.msgs[r];
                for (e, &(c, s)) in row.iter().enumerate() {
                    let s = usize::from(s) % z;
                    let base = c * z;
                    let mut v = base + s;
                    for k in 0..z {
                        let msg = _mm256_loadu_ps(mrow.as_ptr().add((e * z + k) * NR_BATCH));
                        let pv = _mm256_loadu_ps(self.post.as_ptr().add(v * NR_BATCH));
                        let ext = _mm256_sub_ps(pv, msg);
                        let is_neg = _mm256_cmp_ps(ext, zero, _CMP_LT_OQ);
                        self.negatives[k] = _mm256_sub_ps(self.negatives[k], is_neg);
                        let mag = _mm256_andnot_ps(sign_mask, ext);
                        let lt = _mm256_cmp_ps(self.min1[k], mag, _CMP_LT_OQ);
                        let cand = _mm256_min_ps(self.min2[k], mag);
                        self.min2[k] = _mm256_blendv_ps(cand, self.min1[k], lt);
                        self.min1[k] = _mm256_min_ps(self.min1[k], mag);
                        self.idx1[k] =
                            _mm256_blendv_ps(self.idx1[k], _mm256_set1_ps(e as f32), lt);
                        v += 1;
                        if v == base + z {
                            v = base;
                        }
                    }
                }

                for k in 0..z {
                    let negi = _mm256_cvtps_epi32(self.negatives[k]);
                    let parity = _mm256_and_si256(negi, int_one);
                    let odd_mask = _mm256_cmpeq_epi32(parity, int_one);
                    self.negatives[k] =
                        _mm256_blendv_ps(one, minus_one, _mm256_castsi256_ps(odd_mask));
                }

                let mrow = &mut self.msgs[r];
                for (e, &(c, s)) in row.iter().enumerate() {
                    let s = usize::from(s) % z;
                    let base = c * z;
                    let mut v = base + s;
                    for k in 0..z {
                        let slot = (e * z + k) * NR_BATCH;
                        let old = _mm256_loadu_ps(mrow.as_ptr().add(slot));
                        let pv = _mm256_loadu_ps(self.post.as_ptr().add(v * NR_BATCH));
                        let ext = _mm256_sub_ps(pv, old);
                        let is_neg = _mm256_cmp_ps(ext, zero, _CMP_LT_OQ);
                        let sign_ext = _mm256_blendv_ps(one, minus_one, is_neg);
                        let is_idx1 =
                            _mm256_cmp_ps(self.idx1[k], _mm256_set1_ps(e as f32), _CMP_EQ_OQ);
                        let mag = _mm256_blendv_ps(self.min1[k], self.min2[k], is_idx1);
                        let new = _mm256_mul_ps(
                            _mm256_mul_ps(_mm256_mul_ps(alpha, self.negatives[k]), sign_ext),
                            mag,
                        );
                        _mm256_storeu_ps(mrow.as_mut_ptr().add(slot), new);
                        let updated = _mm256_add_ps(_mm256_sub_ps(pv, old), new);
                        _mm256_storeu_ps(self.post.as_mut_ptr().add(v * NR_BATCH), updated);
                        v += 1;
                        if v == base + z {
                            v = base;
                        }
                    }
                }
            }

            // 判决 + 逐行 syndrome；8 条码字打包在一个 u64 里。
            for v in 0..n {
                let pv = _mm256_loadu_ps(self.post.as_ptr().add(v * NR_BATCH));
                let neg = _mm256_movemask_ps(_mm256_cmp_ps(pv, zero, _CMP_LT_OQ)) as u8;
                for b in 0..NR_BATCH {
                    if !self.converged[b] {
                        self.bits[v * NR_BATCH + b] = (neg >> b) & 1;
                    }
                }
            }
            let mut bad = 0u64;
            for row in rows {
                self.acc.fill(0);
                for &(c, s) in row {
                    let s = usize::from(s) % z;
                    let base = c * z;
                    let mut v = base + s;
                    for slot in self.acc.iter_mut() {
                        let bytes: [u8; 8] = self.bits[v * NR_BATCH..v * NR_BATCH + 8]
                            .try_into()
                            .expect("8 lane");
                        *slot ^= u64::from_le_bytes(bytes);
                        v += 1;
                        if v == base + z {
                            v = base;
                        }
                    }
                }
                for &a in &self.acc {
                    bad |= a;
                }
            }
            let mut all_done = true;
            for b in 0..NR_BATCH {
                if !self.converged[b] {
                    if (bad >> b) & 1 == 0 {
                        self.converged[b] = true;
                    } else {
                        all_done = false;
                    }
                }
            }
            if all_done {
                used = it + 1;
                break;
            }
        }

        NrOutcome {
            iterations: used,
            converged: &self.converged,
            bits: &self.bits,
        }
    }
}

#[cfg(target_arch = "x86_64")]
fn avx2_available() -> bool {
    std::is_x86_feature_detected!("avx2")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn info(k: usize) -> Vec<u8> {
        (0..k).map(|i| u8::from((i * 7 + 3) % 5 < 2)).collect()
    }

    #[test]
    fn avx2_matches_scalar_clean() {
        if !avx2_available() {
            return;
        }
        let code = NrCode::new(BaseGraph::Bg1, 64);
        let mut llrs = Vec::new();
        let mut inputs = Vec::new();
        for _ in 0..NR_BATCH {
            let payload = info(code.k());
            let cw = code.encode(&payload);
            assert!(code.syndrome_ok(&cw));
            llrs.push(
                cw.iter()
                    .map(|&b| if b == 0 { 8.0f32 } else { -8.0 })
                    .collect::<Vec<f32>>(),
            );
            inputs.push(payload);
        }
        let mut scratch = NrAvx2Scratch::new(BaseGraph::Bg1, 64);
        let out = scratch.decode_f32(&llrs, 20);
        for b in 0..NR_BATCH {
            let reference = code.decode_f32(&llrs[b], 20);
            assert_eq!(out.bits_of(b), reference.bits, "干净第 {b} 条 f32 位不一致");
            assert_eq!(out.converged[b], reference.converged);
            assert_eq!(&reference.bits[..code.k()], &inputs[b][..]);
        }
    }

    #[test]
    fn avx2_matches_scalar_noisy() {
        if !avx2_available() {
            return;
        }
        let code = NrCode::new(BaseGraph::Bg2, 32);
        let mut llrs = Vec::new();
        for b in 0..NR_BATCH {
            let payload = info(code.k());
            let cw = code.encode(&payload);
            let llr: Vec<f32> = cw
                .iter()
                .enumerate()
                .map(|(v, &bit)| {
                    let base = if bit == 0 { 6.0 } else { -6.0 };
                    let noise = ((v * 13 + b * 7) % 11) as f32 - 5.0;
                    base + noise
                })
                .collect();
            llrs.push(llr);
        }
        let mut scratch = NrAvx2Scratch::new(BaseGraph::Bg2, 32);
        let out = scratch.decode_f32(&llrs, 20);
        for b in 0..NR_BATCH {
            let reference = code.decode_f32(&llrs[b], 20);
            assert_eq!(
                out.bits_of(b),
                reference.bits,
                "带噪第 {b} 条 f32 位不一致"
            );
            assert_eq!(out.converged[b], reference.converged, "第 {b} 条收敛标志");
        }
    }

    #[test]
    fn avx2_extreme_f32_matches_scalar() {
        if !avx2_available() {
            return;
        }
        let code = NrCode::new(BaseGraph::Bg1, 64);
        let mut llrs = Vec::new();
        for _ in 0..NR_BATCH {
            let cw = code.encode(&info(code.k()));
            llrs.push(
                cw.iter()
                    .map(|&bit| if bit == 0 { 1.0e6 } else { -1.0e6 })
                    .collect::<Vec<f32>>(),
            );
        }
        let mut scratch = NrAvx2Scratch::new(BaseGraph::Bg1, 64);
        let out = scratch.decode_f32(&llrs, 20);
        for b in 0..NR_BATCH {
            let reference = code.decode_f32(&llrs[b], 20);
            assert_eq!(out.bits_of(b), reference.bits, "极端 LLR 第 {b} 条");
            assert_eq!(out.converged[b], reference.converged);
        }
    }
}

