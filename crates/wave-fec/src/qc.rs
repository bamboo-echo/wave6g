//! 最小 QC-LDPC：`Z=32`、4×8 块、码率 1/2。
//!
//! 结构：
//!
//! ```text
//! H = [ H_u (4×4 块) | H_p (4×4 块) ]
//! H_u[r][c] = 循环移位 shift(r,c)
//! H_p = 下双对角：[I 0 0 0; I I 0 0; 0 I I 0; 0 0 I I]
//! ```
//!
//! 编码因此是"块累加"：`p0 = H_u0·u`，`p1 = H_u1·u + p0`，依此类推，
//! 不需要通用高斯消元。

use std::sync::OnceLock;

/// 提升因子。
pub const Z: usize = 32;
/// 块行数。
pub const MB: usize = 4;
/// 块列数。
pub const NB: usize = 8;
/// 码长（比特）。
pub const N: usize = NB * Z;
/// 信息位长度。
pub const K: usize = (NB - MB) * Z;

const ALPHA: f32 = 0.8;

fn shift(r: usize, c: usize) -> usize {
    (r * 7 + c * 11 + r * c * 3) % Z
}

fn build_rows() -> Vec<Vec<usize>> {
    let mut rows = Vec::with_capacity(MB * Z);
    for r in 0..MB {
        for i in 0..Z {
            let mut row = Vec::with_capacity(6);
            for c in 0..(NB - MB) {
                row.push(c * Z + (i + shift(r, c)) % Z);
            }
            match r {
                0 => row.push(4 * Z + i),
                1 => {
                    row.push(4 * Z + i);
                    row.push(5 * Z + i);
                }
                2 => {
                    row.push(5 * Z + i);
                    row.push(6 * Z + i);
                }
                3 => {
                    row.push(6 * Z + i);
                    row.push(7 * Z + i);
                }
                _ => unreachable!(),
            }
            rows.push(row);
        }
    }
    rows
}

fn rows() -> &'static [Vec<usize>] {
    static ROWS: OnceLock<Vec<Vec<usize>>> = OnceLock::new();
    ROWS.get_or_init(build_rows)
}

/// 码率（信息位 / 码长）。
#[must_use]
pub fn rate() -> f32 {
    K as f32 / N as f32
}

/// 编码：输入 `K` 个比特（0/1），返回 `N` 个比特的系统码字。
///
/// # Panics
///
/// 输入长度不是 `K` 时 panic。
#[must_use]
pub fn encode(u: &[u8]) -> Vec<u8> {
    assert_eq!(u.len(), K, "信息位长度必须是 {K}");
    let mut cw = vec![0u8; N];
    cw[..K].copy_from_slice(u);
    let mut parity = vec![0u8; MB * Z];
    for r in 0..MB {
        let mut acc = vec![0u8; Z];
        for c in 0..(NB - MB) {
            let s = shift(r, c);
            for i in 0..Z {
                acc[i] ^= u[c * Z + (i + s) % Z];
            }
        }
        if r > 0 {
            for i in 0..Z {
                acc[i] ^= parity[(r - 1) * Z + i];
            }
        }
        parity[r * Z..(r + 1) * Z].copy_from_slice(&acc);
        cw[(MB + r) * Z..(MB + r + 1) * Z].copy_from_slice(&acc);
    }
    cw
}

/// 校验：`H·c = 0` 返回真。
#[must_use]
pub fn syndrome_ok(bits: &[u8]) -> bool {
    for row in rows() {
        let mut parity = 0u8;
        for &v in row {
            parity ^= bits[v];
        }
        if parity != 0 {
            return false;
        }
    }
    true
}

/// 一次解码的读数。
#[derive(Clone, Debug)]
pub struct DecodeResult {
    /// 硬判决比特。
    pub bits: Vec<u8>,
    /// 实际迭代次数。
    pub iterations: usize,
    /// 是否在迭代内校验通过。
    pub converged: bool,
}

/// 分层归一化 min-sum，f32 LLR。
#[must_use]
pub fn decode_f32(llr: &[f32], iters: usize) -> DecodeResult {
    assert_eq!(llr.len(), N);
    let rows = rows();
    let mut post = llr.to_vec();
    let mut msgs: Vec<Vec<f32>> = rows.iter().map(|row| vec![0.0; row.len()]).collect();
    let mut bits = vec![0u8; N];

    for it in 0..iters {
        for (r, row) in rows.iter().enumerate() {
            let mut min1 = f32::INFINITY;
            let mut min2 = f32::INFINITY;
            let mut idx1 = 0usize;
            let mut negatives = 0usize;

            for (e, &v) in row.iter().enumerate() {
                let ext = post[v] - msgs[r][e];
                if ext < 0.0 {
                    negatives += 1;
                }
                let mag = ext.abs();
                if mag < min1 {
                    min2 = min1;
                    min1 = mag;
                    idx1 = e;
                } else if mag < min2 {
                    min2 = mag;
                }
            }

            let sign_all = if negatives % 2 == 1 { -1.0f32 } else { 1.0 };
            for (e, &v) in row.iter().enumerate() {
                let ext = post[v] - msgs[r][e];
                let sign_ext = if ext < 0.0 { -1.0f32 } else { 1.0 };
                let mag = if e == idx1 { min2 } else { min1 };
                let new = ALPHA * sign_all * sign_ext * mag;
                post[v] += new - msgs[r][e];
                msgs[r][e] = new;
            }
        }

        for i in 0..N {
            bits[i] = u8::from(post[i] < 0.0);
        }
        if syndrome_ok(&bits) {
            return DecodeResult {
                bits,
                iterations: it + 1,
                converged: true,
            };
        }
    }

    DecodeResult {
        bits,
        iterations: iters,
        converged: false,
    }
}

/// 定点 min-sum：输入 i8 LLR，消息 i8、后验 i16。
///
/// 这条路径是给 FPAG/流式接口用的：没有浮点，逐边只做比较与加减。
#[must_use]
pub fn decode_i8(llr: &[i8], iters: usize) -> DecodeResult {
    assert_eq!(llr.len(), N);
    let rows = rows();
    let mut post: Vec<i16> = llr.iter().map(|&v| i16::from(v)).collect();
    let mut msgs: Vec<Vec<i8>> = rows.iter().map(|row| vec![0i8; row.len()]).collect();
    let mut bits = vec![0u8; N];

    for it in 0..iters {
        for (r, row) in rows.iter().enumerate() {
            let mut min1 = i16::MAX;
            let mut min2 = i16::MAX;
            let mut idx1 = 0usize;
            let mut negatives = 0usize;

            for (e, &v) in row.iter().enumerate() {
                let ext = post[v] - i16::from(msgs[r][e]);
                if ext < 0 {
                    negatives += 1;
                }
                let mag = ext.abs();
                if mag < min1 {
                    min2 = min1;
                    min1 = mag;
                    idx1 = e;
                } else if mag < min2 {
                    min2 = mag;
                }
            }

            let sign_all = if negatives % 2 == 1 { -1i16 } else { 1 };
            for (e, &v) in row.iter().enumerate() {
                let ext = post[v] - i16::from(msgs[r][e]);
                let sign_ext = if ext < 0 { -1i16 } else { 1 };
                let mag = if e == idx1 { min2 } else { min1 };
                let signed = (sign_all * sign_ext * mag).clamp(-127, 127);
                #[allow(clippy::cast_possible_truncation)]
                let new = signed as i8;
                post[v] = (post[v] + i16::from(new) - i16::from(msgs[r][e])).clamp(-2048, 2048);
                msgs[r][e] = new;
            }
        }

        for i in 0..N {
            bits[i] = u8::from(post[i] < 0);
        }
        if syndrome_ok(&bits) {
            return DecodeResult {
                bits,
                iterations: it + 1,
                converged: true,
            };
        }
    }

    DecodeResult {
        bits,
        iterations: iters,
        converged: false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wave_core::{Complex32, Rng, add_awgn};

    fn random_bits(len: usize, rng: &mut Rng) -> Vec<u8> {
        let mut out = Vec::with_capacity(len);
        while out.len() < len {
            let word = rng.next_u64();
            for bit in 0..64 {
                if out.len() == len {
                    break;
                }
                out.push(((word >> bit) & 1) as u8);
            }
        }
        out
    }

    fn bpsk_llr(bits: &[u8], sigma: f32, rng: &mut Rng) -> Vec<f32> {
        bits.iter()
            .map(|&bit| {
                let symbol = if bit == 0 { 1.0 } else { -1.0 };
                let mut sample = Complex32::new(symbol, 0.0);
                add_awgn(std::slice::from_mut(&mut sample), sigma, rng);
                2.0 * sample.re / (sigma * sigma)
            })
            .collect()
    }

    #[test]
    fn encoded_words_satisfy_checks() {
        let mut rng = Rng::new(11);
        for _ in 0..20 {
            let u = random_bits(K, &mut rng);
            let cw = encode(&u);
            assert!(syndrome_ok(&cw));
        }
    }

    #[test]
    fn clean_decode_returns_info_bits() {
        let mut rng = Rng::new(12);
        let u = random_bits(K, &mut rng);
        let cw = encode(&u);
        let llr: Vec<f32> = cw
            .iter()
            .map(|&bit| if bit == 0 { 8.0 } else { -8.0 })
            .collect();
        let result = decode_f32(&llr, 20);
        assert!(result.converged);
        assert_eq!(&result.bits[..K], &u[..]);
    }

    #[test]
    fn fixed_point_clean_decode() {
        let mut rng = Rng::new(13);
        let u = random_bits(K, &mut rng);
        let cw = encode(&u);
        let llr: Vec<i8> = cw
            .iter()
            .map(|&bit| if bit == 0 { 16 } else { -16 })
            .collect();
        let result = decode_i8(&llr, 20);
        assert!(result.converged);
        assert_eq!(&result.bits[..K], &u[..]);
    }

    #[test]
    fn ber_falls_with_snr() {
        let mut rng = Rng::new(14);
        let mut previous = 1.0f32;
        for db in [2.0f32, 3.0, 4.0] {
            let ebno = 10f32.powf(db / 10.0);
            let sigma = (1.0 / (2.0 * rate() * ebno)).sqrt();
            let mut errors = 0usize;
            let mut total = 0usize;
            for _ in 0..30 {
                let u = random_bits(K, &mut rng);
                let cw = encode(&u);
                let llr = bpsk_llr(&cw, sigma, &mut rng);
                let result = decode_f32(&llr, 30);
                for i in 0..K {
                    if result.bits[i] != u[i] {
                        errors += 1;
                    }
                }
                total += K;
            }
            let ber = errors as f32 / total as f32;
            assert!(
                ber <= previous + 0.02,
                "{db} dB 的 BER={ber} 反而高于上一档 {previous}"
            );
            previous = ber;
        }
    }
}
