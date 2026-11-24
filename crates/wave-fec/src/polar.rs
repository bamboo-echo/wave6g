//! 38.212 Polar 码：可靠性序列选位、编码、SC 解码。
//!
//! 当前只做 `n <= 1024` 的母码，不含 5.4.1 的速率匹配与 5.4.1.1 的子块交织；
//! 编码输出是完整 `n` 比特码字。

use crate::polar_tables::POLAR_SEQ;

/// 一个 `(n, k)` Polar 码。
pub struct PolarCode {
    n: usize,
    k: usize,
    info: Vec<usize>,
    frozen: Vec<bool>,
}

impl PolarCode {
    /// 按 38.212 可靠性序列构造。
    ///
    /// # Panics
    ///
    /// `n` 不是 32..=1024 的 2 的幂，或 `k > n` 时 panic。
    #[must_use]
    pub fn new(k: usize, n: usize) -> Self {
        assert!(n.is_power_of_two() && (32..=1024).contains(&n), "n={n} 非法");
        assert!(k <= n, "k={k} > n={n}");
        let order: Vec<usize> = POLAR_SEQ
            .iter()
            .map(|&v| usize::from(v))
            .filter(|&v| v < n)
            .collect();
        assert_eq!(order.len(), n, "可靠性序列过滤后长度不对");
        let mut info = order[n - k..].to_vec();
        info.sort_unstable();
        let mut frozen = vec![true; n];
        for &i in &info {
            frozen[i] = false;
        }
        Self { n, k, info, frozen }
    }

    /// 码长。
    #[must_use]
    pub fn n(&self) -> usize {
        self.n
    }

    /// 信息位长度。
    #[must_use]
    pub fn k(&self) -> usize {
        self.k
    }

    /// 信息位位置（升序）。
    #[must_use]
    pub fn info_positions(&self) -> &[usize] {
        &self.info
    }

    /// 编码：`x = u * G_n`，`G_n = F^{⊗ log2(n)}`。
    ///
    /// # Panics
    ///
    /// `payload.len() != k` 时 panic。
    #[must_use]
    pub fn encode(&self, payload: &[u8]) -> Vec<u8> {
        assert_eq!(payload.len(), self.k);
        let mut x = vec![0u8; self.n];
        for (&pos, &bit) in self.info.iter().zip(payload) {
            x[pos] = bit & 1;
        }
        let mut step = 1usize;
        while step < self.n {
            for base in (0..self.n).step_by(2 * step) {
                for j in 0..step {
                    x[base + j] ^= x[base + j + step];
                }
            }
            step *= 2;
        }
        x
    }

    /// SC 解码，返回 `k` 个信息位。
    ///
    /// # Panics
    ///
    /// `llr.len() != n` 时 panic。
    #[must_use]
    pub fn decode_sc(&self, llr: &[f32]) -> Vec<u8> {
        assert_eq!(llr.len(), self.n);
        let mut u = vec![0u8; self.n];
        let mut beta = vec![0u8; self.n];
        self.sc_node(0, self.n, llr, &mut u, &mut beta);
        self.info.iter().map(|&i| u[i]).collect()
    }

    /// 38.212 5.4.1 速率匹配：32 子块交织 + 循环缓冲选择。
    ///
    /// `E >= N` 时重复；`E < N` 时按 `K/E <= 7/16` 选打孔（取尾部），
    /// 否则选缩短（取头部）。不含 5.4.1.3 的码字级三角交织（仅上行使用）。
    ///
    /// # Panics
    ///
    /// `cw.len() != n` 时 panic。
    #[must_use]
    pub fn rate_match(&self, cw: &[u8], e_len: usize) -> Vec<u8> {
        assert_eq!(cw.len(), self.n);
        let y = subblock_interleave(cw);
        let mut out = vec![0u8; e_len];
        if e_len >= self.n {
            for (k, b) in out.iter_mut().enumerate() {
                *b = y[k % self.n];
            }
        } else if self.k * 16 <= 7 * e_len {
            // 打孔：丢掉最前面的 N-E 位。
            out.copy_from_slice(&y[self.n - e_len..]);
        } else {
            // 缩短：丢掉最后面的 N-E 位。
            out.copy_from_slice(&y[..e_len]);
        }
        out
    }

    /// 速率匹配的逆：把 `E` 个 LLR 还原到 `N` 个母码 LLR。
    ///
    /// 打孔位置填 0（未知），缩短位置填 `+30`（确定为 0），重复位置累加。
    ///
    /// # Panics
    ///
    /// `llr.len() != e_len` 时 panic。
    #[must_use]
    pub fn rate_recover(&self, llr: &[f32], e_len: usize) -> Vec<f32> {
        assert_eq!(llr.len(), e_len);
        let n = self.n;
        let mut y = vec![0.0f32; n];
        if e_len >= n {
            for (k, &v) in llr.iter().enumerate() {
                y[k % n] += v;
            }
        } else if self.k * 16 <= 7 * e_len {
            y[n - e_len..].copy_from_slice(llr);
        } else {
            y[..e_len].copy_from_slice(llr);
            for v in &mut y[e_len..] {
                *v = 30.0;
            }
        }

        let block = n / 32;
        let mut d = vec![0.0f32; n];
        for (i, &v) in y.iter().enumerate() {
            let sub = 32 * i / n;
            d[SUBBLOCK_PERM[sub] * block + i % block] = v;
        }
        d
    }

    fn sc_node(&self, offset: usize, size: usize, llr: &[f32], u: &mut [u8], beta: &mut [u8]) {
        if size == 1 {
            let bit = if self.frozen[offset] {
                0
            } else {
                u8::from(llr[0] < 0.0)
            };
            u[offset] = bit;
            beta[offset] = bit;
            return;
        }
        // n <= 1024，半长最大 512；栈上数组避免每个节点堆分配。
        let mut a = [0.0f32; 512];
        let mut b = [0.0f32; 512];
        let half = size / 2;
        for i in 0..half {
            a[i] = f_op(llr[i], llr[i + half]);
        }
        self.sc_node(offset, half, &a[..half], u, beta);
        for i in 0..half {
            b[i] = llr[i + half] + (1.0 - 2.0 * f32::from(beta[offset + i])) * llr[i];
        }
        self.sc_node(offset + half, half, &b[..half], u, beta);
        // 左子树 beta 在 [offset, offset+half)，右子树在 [offset+half, offset+size)；
        // 就地合并成父节点部分和。
        for i in 0..half {
            beta[offset + i] ^= beta[offset + half + i];
        }
    }
}

/// 38.212 表 5.4.1.1-1 的 32 子块交织置换。
const SUBBLOCK_PERM: [usize; 32] = [
    0, 1, 2, 4, 3, 5, 6, 7, 8, 16, 9, 17, 10, 18, 11, 19, 12, 20, 13, 21, 14, 22, 15, 23, 24, 25,
    26, 28, 27, 29, 30, 31,
];

/// 38.212 5.4.1.1 子块交织：`y[n] = d[perm[32n/N]*N/32 + n%(N/32)]`。
fn subblock_interleave(d: &[u8]) -> Vec<u8> {
    let n = d.len();
    assert!(n % 32 == 0, "N={n} 不是 32 的倍数");
    let block = n / 32;
    (0..n)
        .map(|i| {
            let sub = 32 * i / n;
            d[SUBBLOCK_PERM[sub] * block + i % block]
        })
        .collect()
}

/// 38.212 的 `f` 运算：`sign(a)sign(b)min(|a|,|b|)`。
fn f_op(a: f32, b: f32) -> f32 {
    let sign = if (a < 0.0) ^ (b < 0.0) { -1.0 } else { 1.0 };
    sign * a.abs().min(b.abs())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn payload(k: usize) -> Vec<u8> {
        (0..k).map(|i| u8::from((i * 5 + 1) % 7 < 3)).collect()
    }

    #[test]
    fn info_positions_are_reliable() {
        let code = PolarCode::new(100, 512);
        assert_eq!(code.info_positions().len(), 100);
        // 由序列反推每个信道的可靠排名。
        let mut rank = vec![0usize; 512];
        let mut pos = 0usize;
        for ch in POLAR_SEQ.iter().map(|&v| usize::from(v)).filter(|&v| v < 512) {
            rank[ch] = pos;
            pos += 1;
        }
        let min_info = code.info_positions().iter().map(|&i| rank[i]).min().unwrap();
        for i in 0..512 {
            if code.frozen[i] {
                assert!(rank[i] < min_info, "冻结信道 {i} 比信息信道更可靠");
            }
        }
    }

    #[test]
    fn encode_known_py3gpp_vectors() {
        let text = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../data/nr/vectors/polar.txt"
        ));
        let mut lines = text.lines();
        let mut cases = 0usize;
        while let Some(header) = lines.next() {
            let Some(rest) = header.strip_prefix("case ") else {
                continue;
            };
            let mut k = 0usize;
            let mut n = 0usize;
            for kv in rest.split(' ') {
                let Some((key, value)) = kv.split_once('=') else {
                    continue;
                };
                let value: usize = value.parse().unwrap();
                match key {
                    "k" => k = value,
                    "n" => n = value,
                    _ => {}
                }
            }
            let payload_line = lines.next().expect("缺 payload");
            let cw_line = lines.next().expect("缺 cw");
            let info: Vec<u8> = payload_line
                .strip_prefix("payload=")
                .unwrap()
                .bytes()
                .map(|b| u8::from(b == b'1'))
                .collect();
            let expected: Vec<u8> = cw_line
                .strip_prefix("cw=")
                .unwrap()
                .bytes()
                .map(|b| u8::from(b == b'1'))
                .collect();
            let code = PolarCode::new(k, n);
            let ours = code.encode(&info);
            let diffs: Vec<usize> = (0..n).filter(|&i| ours[i] != expected[i]).collect();
            assert!(
                diffs.is_empty(),
                "Polar k={k} n={n}: {} 位不一致，前几个 {:?}",
                diffs.len(),
                &diffs[..diffs.len().min(8)]
            );
            cases += 1;
        }
        assert!(cases >= 3, "Polar 向量不足");
    }

    #[test]
    fn rate_match_repetition_matches_py3gpp() {
        let text = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../data/nr/vectors/polar_rate_match.txt"
        ));
        let mut lines = text.lines();
        let mut cases = 0usize;
        while let Some(header) = lines.next() {
            let Some(rest) = header.strip_prefix("case ") else {
                continue;
            };
            let mut k = 0usize;
            let mut n = 0usize;
            let mut e_len = 0usize;
            for kv in rest.split(' ') {
                let Some((key, value)) = kv.split_once('=') else {
                    continue;
                };
                let value: usize = value.parse().unwrap();
                match key {
                    "k" => k = value,
                    "n" => n = value,
                    "E" => e_len = value,
                    _ => {}
                }
            }
            let payload_line = lines.next().expect("缺 payload");
            let e_line = lines.next().expect("缺 e");
            let info: Vec<u8> = payload_line
                .strip_prefix("payload=")
                .unwrap()
                .bytes()
                .map(|b| u8::from(b == b'1'))
                .collect();
            let expected: Vec<u8> = e_line
                .strip_prefix("e=")
                .unwrap()
                .bytes()
                .map(|b| u8::from(b == b'1'))
                .collect();
            let code = PolarCode::new(k, n);
            let cw = code.encode(&info);
            let ours = code.rate_match(&cw, e_len);
            assert_eq!(ours, expected, "Polar 速率匹配 k={k} n={n} E={e_len}");
            cases += 1;
        }
        assert!(cases >= 3, "Polar 速率匹配向量不足");
    }

    #[test]
    fn rate_match_punctures_or_shortens() {
        let code = PolarCode::new(100, 512);
        let cw = code.encode(&payload(100));
        let y = subblock_interleave(&cw);
        // K/E = 100/300 = 0.333 <= 7/16：打孔，取尾部。
        let punctured = code.rate_match(&cw, 300);
        assert_eq!(punctured, y[212..]);
        // K/E = 100/200 = 0.5 > 7/16：缩短，取头部。
        let shortened = code.rate_match(&cw, 200);
        assert_eq!(shortened, y[..200]);
    }

    #[test]
    fn clean_repetition_roundtrip() {
        let code = PolarCode::new(100, 512);
        let info = payload(100);
        let cw = code.encode(&info);
        let e = code.rate_match(&cw, 800);
        let llr: Vec<f32> = e
            .iter()
            .map(|&b| if b == 0 { 4.0 } else { -4.0 })
            .collect();
        let recovered = code.rate_recover(&llr, 800);
        assert_eq!(code.decode_sc(&recovered), info);
    }

    #[test]
    fn sc_decodes_clean_codewords() {
        for (k, n) in [(100usize, 512usize), (64, 128), (32, 64), (256, 1024)] {
            let code = PolarCode::new(k, n);
            let info = payload(k);
            let cw = code.encode(&info);
            let llr: Vec<f32> = cw
                .iter()
                .map(|&b| if b == 0 { 8.0 } else { -8.0 })
                .collect();
            assert_eq!(code.decode_sc(&llr), info, "k={k} n={n} 干净码字 SC 解码错");
        }
    }
}
