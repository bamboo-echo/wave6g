//! CP-OFDM 与方形 QAM 映射/软解映射。
//!
//! 边界：只做理想同步、理想信道估计下的 AWGN/平坦信道；没有导频、均衡、
//! CFO/定时同步，也没有窗口化和 PAPR 处理。

#![forbid(unsafe_code)]

pub mod ofdm;
pub mod qam;

pub use ofdm::{Ofdm, Tap};
pub use qam::{Modulation, demap_llr, map_bits};
