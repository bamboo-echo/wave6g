//! 38.212 的 CRC24A：`D^24 + D^23 + D^18 + D^17 + D^14 + D^11 + D^10
//! + D^7 + D^6 + D^5 + D^4 + D^3 + D + 1`，即 `0x864CFB`。
//!
//! 与 38.212 一致，CRC 直接由信息位算寄存器余数（不额外补 24 个零），
//! 然后按高位在前追加。

const POLY: u32 = 0x864C_FB;
const MASK: u32 = 0x00FF_FFFF;

/// 计算 24 位 CRC 余数。
#[must_use]
pub fn crc24a(bits: &[u8]) -> u32 {
    let mut crc = 0u32;
    for &bit in bits {
        let msb = (crc >> 23) & 1;
        crc = (crc << 1) & MASK;
        if msb != u32::from(bit & 1) {
            crc ^= POLY;
        }
    }
    crc
}

/// 追加 24 位 CRC，返回 `bits.len() + 24` 的帧。
#[must_use]
pub fn append_crc24a(bits: &[u8]) -> Vec<u8> {
    let crc = crc24a(bits);
    let mut out = Vec::with_capacity(bits.len() + 24);
    out.extend_from_slice(bits);
    for i in 0..24 {
        out.push(((crc >> (23 - i)) & 1) as u8);
    }
    out
}

/// 校验带 CRC 的帧；长度至少 24。
#[must_use]
pub fn check_crc24a(bits: &[u8]) -> bool {
    bits.len() >= 24 && crc24a(bits) == 0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_py3gpp_vector() {
        // py3gpp 0.6.0 nrCRCEncode(info, "24A") 的输出。
        let info = [1u8, 0, 1, 1, 0, 0, 1, 0, 1];
        let expected = [
            1u8, 0, 1, 1, 0, 0, 1, 0, 1, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 1, 0, 1, 1, 1, 0,
            1, 1, 0, 1, 0, 0, 1,
        ];
        assert_eq!(append_crc24a(&info), expected);
        assert!(check_crc24a(&expected));
    }

    #[test]
    fn detects_single_bit_error() {
        let info: Vec<u8> = (0..100).map(|i| u8::from(i % 3 == 0)).collect();
        let framed = append_crc24a(&info);
        assert!(check_crc24a(&framed));
        for pos in [0usize, 37, 99, 100, 123] {
            let mut bad = framed.clone();
            bad[pos] ^= 1;
            assert!(!check_crc24a(&bad), "第 {pos} 位翻转未检出");
        }
    }
}
