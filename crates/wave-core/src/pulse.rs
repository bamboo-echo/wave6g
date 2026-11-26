//! 根升余弦（rRC）脉冲：连续时间公式 + 离散抽头。
//!
//! 超奈奎斯特里脉冲不再满足 Nyquist 条件，符号间隔 `τT`（τ<1）会让相邻脉冲
//! 在采样点上互相重叠，所以这里保留连续公式，允许在非整数采样点取值。

/// 根升余弦脉冲在 `t`（单位：符号周期 `T`）处的值。
///
/// `beta` 是滚降系数，`0 <= beta <= 1`；`|t| > span` 时不截断，由调用方决定窗长。
#[must_use]
pub fn rrc(t: f32, beta: f32) -> f32 {
    let beta = beta.clamp(0.0, 1.0);
    if t.abs() < 1e-8 {
        return 1.0 - beta + 4.0 * beta / core::f32::consts::PI;
    }
    let denom = 1.0 - (4.0 * beta * t).powi(2);
    if denom.abs() < 1e-4 {
        // 4βt = ±1 的可去奇点，用极限值，避免数值炸掉。
        let c = core::f32::consts::PI / (4.0 * beta);
        return beta / core::f32::consts::SQRT_2
            * ((1.0 + 2.0 / core::f32::consts::PI) * c.sin()
                + (1.0 - 2.0 / core::f32::consts::PI) * c.cos());
    }
    let num = (core::f32::consts::PI * t * (1.0 - beta)).sin()
        + 4.0 * beta * t * (core::f32::consts::PI * t * (1.0 + beta)).cos();
    num / (core::f32::consts::PI * t * denom)
}

/// 离散 rRC 抽头，中心在 `span * sps`，长度 `2 * span * sps + 1`。
#[must_use]
pub fn rrc_taps(sps: usize, span: usize, beta: f32) -> Vec<f32> {
    let len = 2 * span * sps + 1;
    (0..len)
        .map(|i| {
            let t = (i as f32 - (span * sps) as f32) / sps as f32;
            rrc(t, beta)
        })
        .collect()
}

/// 带窗的连续脉冲：`|t| > span` 返回 0。
#[must_use]
pub fn rrc_windowed(t: f32, beta: f32, span: f32) -> f32 {
    if t.abs() > span { 0.0 } else { rrc(t, beta) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn peak_and_symmetry() {
        let p = rrc(0.0, 0.3);
        assert!((p - (1.0 - 0.3 + 4.0 * 0.3 / core::f32::consts::PI)).abs() < 1e-6);
        assert!((rrc(0.7, 0.3) - rrc(-0.7, 0.3)).abs() < 1e-6);
    }

    #[test]
    fn taps_center_is_peak() {
        let taps = rrc_taps(8, 4, 0.25);
        let center = 4 * 8;
        assert_eq!(taps.len(), 2 * 4 * 8 + 1);
        assert!((taps[center] - rrc(0.0, 0.25)).abs() < 1e-6);
    }

    #[test]
    fn window_and_symmetry_matrix() {
        for beta in [0.0f32, 0.1, 0.25, 0.5, 0.75, 1.0] {
            for t in [0.01f32, 0.1, 0.37, 0.7, 1.0, 1.3] {
                let left = rrc(-t, beta);
                let right = rrc(t, beta);
                assert!((left - right).abs() < 1e-6, "beta={beta} t={t}");
            }
            assert_eq!(rrc_windowed(2.0, beta, 1.5), 0.0);
            assert!(rrc_windowed(1.0, beta, 1.5).is_finite());
        }
    }

    #[test]
    fn tap_length_and_peak_matrix() {
        for sps in [2usize, 4, 8, 16] {
            for span in [1usize, 2, 4, 8] {
                let taps = rrc_taps(sps, span, 0.3);
                assert_eq!(taps.len(), 2 * span * sps + 1, "sps={sps} span={span}");
                assert!(
                    taps[span * sps].is_finite(),
                    "sps={sps} span={span} 中心不是有限值"
                );
                assert!(taps[span * sps] > 0.5, "中心峰值过小");
            }
        }
    }

    #[test]
    fn singular_point_is_finite() {
        for beta in [0.1f32, 0.25, 0.5, 0.75] {
            let t = 1.0 / (4.0 * beta);
            let value = rrc(t, beta);
            assert!(value.is_finite(), "beta={beta} t={t}: {value}");
            assert!(value.abs() < 2.0, "beta={beta} 奇点值 {value}");
            let near = rrc(t + 1e-5, beta);
            assert!(
                (value - near).abs() < 0.1,
                "beta={beta} 奇点极限不连续: {value} vs {near}"
            );
        }
    }
}
