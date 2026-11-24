//! 单精度复数。只用 `f32`，避免 `num-complex` 这类依赖把内核拖进泛型。

/// 单精度复数。
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Complex32 {
    /// 实部。
    pub re: f32,
    /// 虚部。
    pub im: f32,
}

impl Complex32 {
    /// 零。
    pub const ZERO: Self = Self { re: 0.0, im: 0.0 };

    /// 构造。
    #[must_use]
    pub const fn new(re: f32, im: f32) -> Self {
        Self { re, im }
    }

    /// 共轭。
    #[must_use]
    pub const fn conj(self) -> Self {
        Self {
            re: self.re,
            im: -self.im,
        }
    }

    /// 模平方。
    #[must_use]
    pub fn norm2(self) -> f32 {
        self.re * self.re + self.im * self.im
    }

    /// 乘实数。
    #[must_use]
    pub fn scale(self, k: f32) -> Self {
        Self {
            re: self.re * k,
            im: self.im * k,
        }
    }
}

impl core::ops::Add for Complex32 {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }
}

impl core::ops::Sub for Complex32 {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }
}

impl core::ops::Mul for Complex32 {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.re * rhs.re - self.im * rhs.im,
            self.re * rhs.im + self.im * rhs.re,
        )
    }
}

impl core::ops::AddAssign for Complex32 {
    fn add_assign(&mut self, rhs: Self) {
        self.re += rhs.re;
        self.im += rhs.im;
    }
}
