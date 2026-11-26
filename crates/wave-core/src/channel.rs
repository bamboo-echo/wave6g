//! 确定性噪声源与 AWGN。
//!
//! 用 splitmix64 + Box–Muller，种子固定就能逐位复现整条 BER 曲线；
//! 不引 `rand`，因为这里只需要"可复算"，不需要分布库。

use crate::complex::Complex32;

/// splitmix64 伪随机源。
#[derive(Clone, Debug)]
pub struct Rng {
    state: u64,
}

impl Rng {
    /// 构造。
    #[must_use]
    pub const fn new(seed: u64) -> Self {
        Self {
            state: seed.wrapping_add(0x9E37_79B9_7F4A_7C15),
        }
    }

    /// 下一个 64 位。
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// `[0, 1)` 均匀分布。
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// 标准正态（均值 0、方差 1）。
    pub fn gaussian(&mut self) -> f64 {
        let u1 = self.next_f64().max(f64::MIN_POSITIVE);
        let u2 = self.next_f64();
        (-2.0 * u1.ln()).sqrt() * (2.0 * core::f64::consts::PI * u2).cos()
    }

    /// 标准正态，单精度。
    pub fn gaussian_f32(&mut self) -> f32 {
        #[allow(clippy::cast_possible_truncation)]
        let value = self.gaussian() as f32;
        value
    }
}

/// 给复样本加复高斯噪声，每维方差 `sigma^2`。
pub fn add_awgn(samples: &mut [Complex32], sigma: f32, rng: &mut Rng) {
    for sample in samples {
        sample.re += sigma * rng.gaussian_f32();
        sample.im += sigma * rng.gaussian_f32();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deterministic() {
        let mut a = Rng::new(7);
        let mut b = Rng::new(7);
        for _ in 0..10 {
            assert_eq!(a.next_u64(), b.next_u64());
        }
    }

    #[test]
    fn gaussian_moments() {
        let mut rng = Rng::new(3);
        let n = 20_000;
        let mut sum = 0.0f64;
        let mut sq = 0.0f64;
        for _ in 0..n {
            let x = rng.gaussian();
            sum += x;
            sq += x * x;
        }
        let mean = sum / n as f64;
        let var = sq / n as f64 - mean * mean;
        assert!(mean.abs() < 0.02);
        assert!((var - 1.0).abs() < 0.05);
    }

    #[test]
    fn different_seeds_produce_different_streams() {
        let mut a = Rng::new(1);
        let mut b = Rng::new(2);
        let mut equal = 0usize;
        for _ in 0..64 {
            if a.next_u64() == b.next_u64() {
                equal += 1;
            }
        }
        assert!(equal < 4, "不同种子的流过于相似: {equal}/64 相等");
    }

    #[test]
    fn uniform_range_and_gaussian_finiteness() {
        let mut rng = Rng::new(0x1234_5678);
        for _ in 0..10_000 {
            let u = rng.next_f64();
            assert!((0.0..1.0).contains(&u), "next_f64={u}");
            assert!(rng.gaussian_f32().is_finite());
        }
    }

    #[test]
    fn awgn_zero_is_noop_and_variance_scales() {
        let mut rng = Rng::new(0xdead_beef);
        let original = vec![Complex32::new(1.0, -2.0); 32];
        let mut x = original.clone();
        add_awgn(&mut x, 0.0, &mut rng);
        assert_eq!(x, original);

        let mut samples = vec![Complex32::ZERO; 20_000];
        add_awgn(&mut samples, 0.5, &mut rng);
        let mean_re = samples.iter().map(|s| s.re).sum::<f32>() / samples.len() as f32;
        let mean_im = samples.iter().map(|s| s.im).sum::<f32>() / samples.len() as f32;
        let var_re = samples.iter().map(|s| s.re * s.re).sum::<f32>()
            / samples.len() as f32
            - mean_re * mean_re;
        let var_im = samples.iter().map(|s| s.im * s.im).sum::<f32>()
            / samples.len() as f32
            - mean_im * mean_im;
        assert!(mean_re.abs() < 0.02 && mean_im.abs() < 0.02);
        assert!((var_re - 0.25).abs() < 0.02, "var_re={var_re}");
        assert!((var_im - 0.25).abs() < 0.02, "var_im={var_im}");
    }
}
