//! 基 2 迭代 FFT（Cooley–Tukey），为后面的 OFDM / OTFS 留地基。
//!
//! 输入长度必须是 2 的幂；正向不归一化，反向除以 `n`，满足
//! `ifft(fft(x)) == x` 的逐元素近似。

use crate::complex::Complex32;

/// 原地 FFT。`inverse` 为真时做逆变换（含 `1/n`）。
///
/// # Panics
///
/// 长度不是 2 的幂时 panic。
pub fn fft(x: &mut [Complex32], inverse: bool) {
    let n = x.len();
    assert!(n.is_power_of_two(), "FFT 长度必须是 2 的幂");
    if n <= 1 {
        return;
    }

    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            x.swap(i, j);
        }
    }

    let sign = if inverse { 1.0f32 } else { -1.0 };
    let mut len = 2usize;
    while len <= n {
        let ang = sign * 2.0 * core::f32::consts::PI / len as f32;
        let wlen = Complex32::new(ang.cos(), ang.sin());
        let half = len / 2;
        let mut i = 0usize;
        while i < n {
            let mut w = Complex32::new(1.0, 0.0);
            for k in 0..half {
                let u = x[i + k];
                let v = x[i + k + half] * w;
                x[i + k] = u + v;
                x[i + k + half] = u - v;
                w = w * wlen;
            }
            i += len;
        }
        len <<= 1;
    }

    if inverse {
        let scale = 1.0 / n as f32;
        for value in x.iter_mut() {
            *value = value.scale(scale);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip() {
        let mut x: Vec<Complex32> = (0..16)
            .map(|i| Complex32::new(i as f32, (i * i) as f32))
            .collect();
        let original = x.clone();
        fft(&mut x, false);
        fft(&mut x, true);
        for (a, b) in x.iter().zip(original.iter()) {
            assert!((a.re - b.re).abs() < 1e-4);
            assert!((a.im - b.im).abs() < 1e-4);
        }
    }

    #[test]
    fn impulse_is_flat() {
        let mut x = vec![Complex32::ZERO; 8];
        x[0] = Complex32::new(1.0, 0.0);
        fft(&mut x, false);
        for value in &x {
            assert!((value.re - 1.0).abs() < 1e-6);
            assert!(value.im.abs() < 1e-6);
        }
    }

    fn random_vec(n: usize, seed: u64) -> Vec<Complex32> {
        let mut state = seed;
        (0..n)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                Complex32::new(
                    ((state >> 40) & 0xFF_FFFF) as f32 / 16_777_216.0 - 0.5,
                    ((state >> 16) & 0xFF_FFFF) as f32 / 16_777_216.0 - 0.5,
                )
            })
            .collect()
    }

    #[test]
    fn roundtrip_all_power_sizes() {
        for n in [1usize, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024] {
            let original = random_vec(n, 0x1234 + n as u64);
            let mut x = original.clone();
            fft(&mut x, false);
            fft(&mut x, true);
            for (i, (a, b)) in x.iter().zip(&original).enumerate() {
                assert!(
                    (a.re - b.re).abs() < 2e-4 && (a.im - b.im).abs() < 2e-4,
                    "n={n} i={i}: {a:?} vs {b:?}"
                );
            }
        }
    }

    #[test]
    fn parseval_energy_matrix() {
        for n in [2usize, 4, 8, 64, 256, 1024] {
            let mut x = random_vec(n, 0xabcd + n as u64);
            let time_energy: f32 = x.iter().map(|v| v.norm2()).sum();
            fft(&mut x, false);
            let freq_energy: f32 = x.iter().map(|v| v.norm2()).sum();
            let lhs = freq_energy / n as f32;
            assert!(
                (lhs - time_energy).abs() < 1e-3 * (1.0 + time_energy),
                "n={n}: Parseval {lhs} vs {time_energy}"
            );
        }
    }

    #[test]
    fn dc_and_linearity() {
        let n = 16usize;
        let mut constant = vec![Complex32::new(1.0, 0.0); n];
        fft(&mut constant, false);
        assert!((constant[0].re - n as f32).abs() < 1e-4);
        for v in &constant[1..] {
            assert!(v.norm2() < 1e-6, "常数序列泄漏到非 DC: {v:?}");
        }

        let a = random_vec(n, 0x1111);
        let b = random_vec(n, 0x2222);
        let mut mixed: Vec<Complex32> = a
            .iter()
            .zip(&b)
            .map(|(&x, &y)| x.scale(2.0) + y.scale(-3.0))
            .collect();
        let mut fa = a;
        let mut fb = b;
        fft(&mut fa, false);
        fft(&mut fb, false);
        fft(&mut mixed, false);
        for i in 0..n {
            let expected = fa[i].scale(2.0) + fb[i].scale(-3.0);
            assert!(
                (mixed[i].re - expected.re).abs() < 1e-4
                    && (mixed[i].im - expected.im).abs() < 1e-4,
                "i={i}: {:?} vs {:?}",
                mixed[i],
                expected
            );
        }
    }

    #[test]
    #[should_panic(expected = "FFT 长度必须是 2 的幂")]
    fn fft_rejects_non_power_of_two() {
        let mut x = vec![Complex32::ZERO; 3];
        fft(&mut x, false);
    }
}
