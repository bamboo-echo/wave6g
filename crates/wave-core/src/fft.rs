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
}
