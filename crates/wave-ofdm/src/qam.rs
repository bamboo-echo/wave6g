//! 方形 QAM：Gray 映射与 max-log 软解映射。

use wave_core::Complex32;

/// 支持的调制阶数。
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Modulation {
    /// QPSK，2 bit/符号。
    Qpsk,
    /// 16QAM，4 bit/符号。
    Qam16,
    /// 64QAM，6 bit/符号。
    Qam64,
}

impl Modulation {
    /// 每符号比特数。
    #[must_use]
    pub fn bits_per_symbol(self) -> usize {
        match self {
            Self::Qpsk => 2,
            Self::Qam16 => 4,
            Self::Qam64 => 6,
        }
    }

    /// 星座点数。
    #[must_use]
    pub fn order(self) -> usize {
        1 << self.bits_per_symbol()
    }

    fn axis_bits(self) -> usize {
        self.bits_per_symbol() / 2
    }
}

fn gray_decode(mut gray: usize) -> usize {
    let mut binary = 0;
    while gray != 0 {
        binary ^= gray;
        gray >>= 1;
    }
    binary
}

fn scale(m: Modulation) -> f32 {
    // 方形 QAM 的平均符号能量是 2(M-1)/3，归一化到 1。
    (2.0 * (m.order() - 1) as f32 / 3.0).sqrt()
}

fn axis_level(index: usize, q: usize) -> f32 {
    let max = (1usize << q) - 1;
    2.0 * gray_decode(index) as f32 - max as f32
}

fn point(index: usize, m: Modulation) -> Complex32 {
    let q = m.axis_bits();
    let side = 1usize << q;
    let (i_idx, q_idx) = (index >> q, index & (side - 1));
    let norm = 1.0 / scale(m);
    Complex32::new(
        axis_level(i_idx, q) * norm,
        axis_level(q_idx, q) * norm,
    )
}

/// 把比特映射成单位平均功率的星座点。
///
/// # Panics
///
/// `bits.len()` 不是 `bits_per_symbol` 的整数倍时 panic。
#[must_use]
pub fn map_bits(bits: &[u8], m: Modulation) -> Vec<Complex32> {
    let bps = m.bits_per_symbol();
    assert_eq!(bits.len() % bps, 0, "比特数必须是每符号比特数的整数倍");
    let q = m.axis_bits();
    let side = 1usize << q;
    bits.chunks_exact(bps)
        .map(|chunk| {
            let mut i_idx = 0usize;
            let mut q_idx = 0usize;
            for (j, &bit) in chunk.iter().enumerate() {
                let b = usize::from(bit != 0);
                if j < q {
                    i_idx = (i_idx << 1) | b;
                } else {
                    q_idx = (q_idx << 1) | b;
                }
            }
            debug_assert!(i_idx < side && q_idx < side);
            let norm = 1.0 / scale(m);
            Complex32::new(
                axis_level(i_idx, q) * norm,
                axis_level(q_idx, q) * norm,
            )
        })
        .collect()
}

/// max-log 软解映射：`llr = (d1² - d0²) / sigma2`，正数判 0。
///
/// `sigma2` 是复噪声的每维总方差（`E|n|²`），不是单维方差。
///
/// # Panics
///
/// `sigma2 <= 0` 时 panic。
#[must_use]
pub fn demap_llr(symbols: &[Complex32], sigma2: f32, m: Modulation) -> Vec<f32> {
    assert!(sigma2 > 0.0, "噪声方差必须为正");
    let bps = m.bits_per_symbol();
    let order = m.order();
    let points: Vec<Complex32> = (0..order).map(|p| point(p, m)).collect();
    let mut llr = Vec::with_capacity(symbols.len() * bps);

    for y in symbols {
        let mut d0 = vec![f32::INFINITY; bps];
        let mut d1 = vec![f32::INFINITY; bps];
        for (p, x) in points.iter().enumerate() {
            let d = (y.re - x.re) * (y.re - x.re) + (y.im - x.im) * (y.im - x.im);
            for (j, slot) in d0.iter_mut().enumerate() {
                let bit = (p >> (bps - 1 - j)) & 1;
                if bit == 0 {
                    *slot = slot.min(d);
                } else {
                    d1[j] = d1[j].min(d);
                }
            }
        }
        for j in 0..bps {
            llr.push((d1[j] - d0[j]) / sigma2);
        }
    }
    llr
}

#[cfg(test)]
mod tests {
    use wave_core::Rng;

    use super::*;

    #[test]
    fn average_power_is_one() {
        for m in [Modulation::Qpsk, Modulation::Qam16, Modulation::Qam64] {
            let points: Vec<Complex32> = (0..m.order()).map(|p| point(p, m)).collect();
            let avg: f32 = points.iter().map(|p| p.re * p.re + p.im * p.im).sum::<f32>()
                / points.len() as f32;
            assert!((avg - 1.0).abs() < 1e-6, "{m:?} 平均功率 {avg}");
        }
    }

    #[test]
    fn clean_llr_signs_match_bits() {
        let mut state = 0x1234_5678u32;
        for m in [Modulation::Qpsk, Modulation::Qam16, Modulation::Qam64] {
            let bits: Vec<u8> = (0..m.bits_per_symbol() * 64)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 17;
                    state ^= state << 5;
                    u8::from((state >> 31) & 1 == 1)
                })
                .collect();
            let symbols = map_bits(&bits, m);
            let llr = demap_llr(&symbols, 0.01, m);
            for (i, (&b, &l)) in bits.iter().zip(&llr).enumerate() {
                assert_eq!(b == 0, l >= 0.0, "{m:?} 第 {i} 位");
            }
        }
    }

    #[test]
    fn qpsk_awgn_matches_theory() {
        let m = Modulation::Qpsk;
        let ebn0_db = 6.0f64;
        let ebn0 = 10f64.powf(ebn0_db / 10.0);
        let sigma2 = (1.0 / (2.0 * ebn0)) as f32;
        let mut rng = Rng::new(0x5eed_1234);
        let mut state = 0x9e37_79b9u32;
        let mut errors = 0usize;
        let bits_per_frame = 4096;
        let frames = 200;
        for _ in 0..frames {
            let bits: Vec<u8> = (0..bits_per_frame)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 17;
                    state ^= state << 5;
                    u8::from((state >> 31) & 1 == 1)
                })
                .collect();
            let mut symbols = map_bits(&bits, m);
            let sigma = (sigma2 / 2.0).sqrt();
            for s in &mut symbols {
                s.re += sigma * rng.gaussian_f32();
                s.im += sigma * rng.gaussian_f32();
            }
            let llr = demap_llr(&symbols, sigma2, m);
            errors += bits
                .iter()
                .zip(&llr)
                .filter(|&(b, l)| (*b == 0) != (*l >= 0.0))
                .count();
        }
        let ber = errors as f64 / (frames * bits_per_frame) as f64;
        let theory = 0.5 * erfc((ebn0).sqrt());
        assert!(
            (ber - theory).abs() < 0.001,
            "QPSK BER {ber:.4e} 与理论 {theory:.4e} 差太远"
        );
    }

    #[test]
    fn random_all_orders_clean_roundtrip() {
        let mut state = 0x1234_5678u32;
        for m in [Modulation::Qpsk, Modulation::Qam16, Modulation::Qam64] {
            for frame in 0..4 {
                let bits: Vec<u8> = (0..m.bits_per_symbol() * 1024)
                    .map(|_| {
                        state ^= state << 13;
                        state ^= state >> 17;
                        state ^= state << 5;
                        u8::from((state >> 31) & 1 == 1)
                    })
                    .collect();
                let symbols = map_bits(&bits, m);
                let llr = demap_llr(&symbols, 0.001, m);
                for (i, (&b, &l)) in bits.iter().zip(&llr).enumerate() {
                    assert_eq!(b == 0, l >= 0.0, "{m:?} frame={frame} bit={i}");
                }
            }
        }
    }

    #[test]
    fn llr_is_linear_in_inverse_variance() {
        let mut state = 0x0bad_f00du32;
        for m in [Modulation::Qpsk, Modulation::Qam16, Modulation::Qam64] {
            let bits: Vec<u8> = (0..m.bits_per_symbol() * 64)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 17;
                    state ^= state << 5;
                    u8::from((state >> 31) & 1 == 1)
                })
                .collect();
            let symbols = map_bits(&bits, m);
            let llr_1 = demap_llr(&symbols, 1.0, m);
            let llr_4 = demap_llr(&symbols, 0.25, m);
            for (i, (a, b)) in llr_1.iter().zip(&llr_4).enumerate() {
                assert!(
                    (b - 4.0 * a).abs() <= 1e-5 * (1.0 + b.abs()),
                    "{m:?} bit={i}: {a} vs {b}"
                );
            }
        }
    }

    #[test]
    fn constellation_points_are_distinct_and_normalized() {
        for m in [Modulation::Qpsk, Modulation::Qam16, Modulation::Qam64] {
            let points: Vec<Complex32> = (0..m.order()).map(|p| point(p, m)).collect();
            let mut min_dist = f32::INFINITY;
            for i in 0..points.len() {
                for j in i + 1..points.len() {
                    min_dist = min_dist.min((points[i] - points[j]).norm2().sqrt());
                }
            }
            assert!(min_dist > 0.05, "{m:?} 最小距离 {min_dist}");
            let avg: f32 = points.iter().map(|p| p.norm2()).sum::<f32>() / points.len() as f32;
            assert!((avg - 1.0).abs() < 1e-6, "{m:?} 平均功率 {avg}");
        }
    }

    #[test]
    #[should_panic(expected = "比特数必须是每符号比特数的整数倍")]
    fn map_bits_rejects_partial_symbol() {
        let _ = map_bits(&[0, 1, 1], Modulation::Qam16);
    }

    #[test]
    #[should_panic(expected = "噪声方差必须为正")]
    fn demap_rejects_nonpositive_variance() {
        let _ = demap_llr(&[Complex32::new(1.0, 0.0)], 0.0, Modulation::Qpsk);
    }

    fn erfc(x: f64) -> f64 {
        // Numerical Recipes 近似，绝对误差 < 1.2e-7。
        let z = x.abs();
        let t = 1.0 / (1.0 + 0.5 * z);
        let poly = 1.000_023_68
            + t * (0.374_091_96
                + t * (0.096_784_18
                    + t * (-0.186_288_06
                        + t * (0.278_868_07
                            + t * (-1.135_203_98
                                + t * (1.488_515_87
                                    + t * (-0.822_152_23 + t * 0.170_872_77)))))));
        let ans = t * (-z * z - 1.265_512_23 + t * poly).exp();
        if x >= 0.0 { ans } else { 2.0 - ans }
    }
}
