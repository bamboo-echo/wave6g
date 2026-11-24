//! 38.212 Polar 码：可靠性序列选位、编码、SC 解码。
//!
//! 当前只做 `n <= 1024` 的母码，不含 5.4.1 的速率匹配与 5.4.1.1 的子块交织；
//! 编码输出是完整 `n` 比特码字。

use crate::crc::{append_crc11, append_crc24a, check_crc11, check_crc24a};
use crate::polar_tables::POLAR_SEQ;

/// 一个 `(n, k)` Polar 码。
pub struct PolarCode {
    n: usize,
    k: usize,
    info: Vec<usize>,
    frozen: Vec<bool>,
}

/// 一条 SCL 路径。
#[derive(Clone)]
struct Path {
    metric: f32,
    /// 已判决的 `u`，长度 `n`，只填到当前叶子。
    u: Vec<u8>,
    /// 每层的 alpha LLR。
    alpha: Vec<Vec<f32>>,
    /// 每层的部分和 beta。
    beta: Vec<Vec<u8>>,
    /// 右子树递归前保存的左子树 beta。
    left: Vec<Vec<u8>>,
}

impl Path {
    fn new(llr: &[f32], n: usize) -> Self {
        let levels = n.trailing_zeros() as usize + 1;
        let mut alpha = Vec::with_capacity(levels);
        let mut beta = Vec::with_capacity(levels);
        let mut left = Vec::with_capacity(levels);
        for depth in 0..levels {
            let len = n >> depth;
            alpha.push(vec![0.0f32; len]);
            beta.push(vec![0u8; len]);
            left.push(vec![0u8; len]);
        }
        alpha[0].copy_from_slice(llr);
        Self {
            metric: 0.0,
            u: vec![0u8; n],
            alpha,
            beta,
            left,
        }
    }
}

fn softplus(x: f32) -> f32 {
    if x > 0.0 {
        x + (-x).exp().ln_1p()
    } else {
        x.exp().ln_1p()
    }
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

    fn scl_node(
        &self,
        offset: usize,
        size: usize,
        depth: usize,
        paths: &mut Vec<Path>,
        list_size: usize,
    ) {
        if size == 1 {
            let mut candidates = Vec::with_capacity(paths.len() * 2);
            for path in paths.drain(..) {
                let a = path.alpha[depth][0];
                if self.frozen[offset] {
                    let mut p = path;
                    p.metric += softplus(-a);
                    p.u[offset] = 0;
                    p.beta[depth][0] = 0;
                    candidates.push(p);
                } else {
                    let mut p0 = path.clone();
                    p0.metric += softplus(-a);
                    p0.u[offset] = 0;
                    p0.beta[depth][0] = 0;
                    candidates.push(p0);

                    let mut p1 = path;
                    p1.metric += softplus(a);
                    p1.u[offset] = 1;
                    p1.beta[depth][0] = 1;
                    candidates.push(p1);
                }
            }
            candidates.sort_by(|a, b| a.metric.total_cmp(&b.metric));
            candidates.truncate(list_size);
            *paths = candidates;
            return;
        }

        let half = size / 2;
        for path in paths.iter_mut() {
            for i in 0..half {
                path.alpha[depth + 1][i] =
                    f_op(path.alpha[depth][i], path.alpha[depth][i + half]);
            }
        }
        self.scl_node(offset, half, depth + 1, paths, list_size);

        for path in paths.iter_mut() {
            path.left[depth + 1][..half]
                .copy_from_slice(&path.beta[depth + 1][..half]);
            for i in 0..half {
                let a = path.alpha[depth][i];
                let b = path.alpha[depth][i + half];
                let left_bit = path.left[depth + 1][i];
                path.alpha[depth + 1][i] = b + (1.0 - 2.0 * f32::from(left_bit)) * a;
            }
        }
        self.scl_node(offset + half, half, depth + 1, paths, list_size);

        for path in paths.iter_mut() {
            for i in 0..half {
                path.beta[depth][i] = path.left[depth + 1][i] ^ path.beta[depth + 1][i];
                // SC 合并后右半保持右子树 beta，父节点的 g 运算会读整段。
                path.beta[depth][half + i] = path.beta[depth + 1][i];
            }
        }
    }

    fn scl_paths(&self, llr: &[f32], list_size: usize) -> Vec<Path> {
        assert_eq!(llr.len(), self.n);
        assert!(list_size >= 1, "SCL 列表长度必须 >= 1");
        let mut paths = vec![Path::new(llr, self.n)];
        self.scl_node(0, self.n, 0, &mut paths, list_size);
        paths.sort_by(|a, b| a.metric.total_cmp(&b.metric));
        paths
    }

    /// SCL 解码，返回列表里路径度量最好的 `k` 个信息位。
    ///
    /// `list_size = 1` 时与 [`Self::decode_sc`] 逐位一致。
    ///
    /// # Panics
    ///
    /// `llr.len() != n` 或 `list_size == 0` 时 panic。
    #[must_use]
    pub fn decode_scl(&self, llr: &[f32], list_size: usize) -> Vec<u8> {
        let paths = self.scl_paths(llr, list_size);
        let best = paths.first().expect("至少一条路径");
        self.info.iter().map(|&i| best.u[i]).collect()
    }

    /// 编码 `k-24` 个信息位：先追加 CRC24A，再做 Polar 编码。
    ///
    /// # Panics
    ///
    /// `payload.len() != k - 24` 或 `k < 24` 时 panic。
    #[must_use]
    pub fn encode_crc24(&self, payload: &[u8]) -> Vec<u8> {
        assert!(self.k >= 24, "k={} 不足 24 位 CRC", self.k);
        assert_eq!(payload.len(), self.k - 24, "payload 长度必须是 k-24");
        self.encode(&append_crc24a(payload))
    }

    /// CA-SCL：按路径度量从小到大找第一条 CRC24A 通过的路径。
    ///
    /// 返回 `k-24` 个信息位；没有路径通过 CRC 时返回 `None`。
    ///
    /// # Panics
    ///
    /// `k < 24`、`llr.len() != n` 或 `list_size == 0` 时 panic。
    #[must_use]
    pub fn decode_scl_crc24(&self, llr: &[f32], list_size: usize) -> Option<Vec<u8>> {
        assert!(self.k >= 24, "k={} 不足 24 位 CRC", self.k);
        let paths = self.scl_paths(llr, list_size);
        for path in paths {
            let framed: Vec<u8> = self.info.iter().map(|&i| path.u[i]).collect();
            if check_crc24a(&framed) {
                return Some(framed[..self.k - 24].to_vec());
            }
        }
        None
    }

    /// 编码 `k-11` 个信息位：先追加 CRC11，再做 Polar 编码。
    ///
    /// # Panics
    ///
    /// `payload.len() != k - 11` 或 `k < 11` 时 panic。
    #[must_use]
    pub fn encode_crc11(&self, payload: &[u8]) -> Vec<u8> {
        assert!(self.k >= 11, "k={} 不足 11 位 CRC", self.k);
        assert_eq!(payload.len(), self.k - 11, "payload 长度必须是 k-11");
        self.encode(&append_crc11(payload))
    }

    /// CA-SCL，CRC11 版本。
    ///
    /// # Panics
    ///
    /// `k < 11`、`llr.len() != n` 或 `list_size == 0` 时 panic。
    #[must_use]
    pub fn decode_scl_crc11(&self, llr: &[f32], list_size: usize) -> Option<Vec<u8>> {
        assert!(self.k >= 11, "k={} 不足 11 位 CRC", self.k);
        let paths = self.scl_paths(llr, list_size);
        for path in paths {
            let framed: Vec<u8> = self.info.iter().map(|&i| path.u[i]).collect();
            if check_crc11(&framed) {
                return Some(framed[..self.k - 11].to_vec());
            }
        }
        None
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
    fn scl_list_one_matches_sc() {
        let code = PolarCode::new(100, 512);
        let info = payload(100);
        let cw = code.encode(&info);
        for noise in [0.0f32, 4.0, 8.0] {
            let llr: Vec<f32> = cw
                .iter()
                .enumerate()
                .map(|(i, &b)| {
                    let base = if b == 0 { 8.0 } else { -8.0 };
                    base + if (i * 7 + 3) % 5 == 0 {
                        noise
                    } else {
                        -noise
                    }
                })
                .collect();
            let sc = code.decode_sc(&llr);
            let scl = code.decode_scl(&llr, 1);
            assert_eq!(sc, scl, "noise={noise} 时 SCL L=1 与 SC 不一致");
        }
    }

    #[test]
    fn ca_scl_clean_roundtrip() {
        let code = PolarCode::new(124, 512);
        let info = payload(100);
        let cw = code.encode_crc24(&info);
        let llr: Vec<f32> = cw
            .iter()
            .map(|&b| if b == 0 { 8.0 } else { -8.0 })
            .collect();
        let out = code
            .decode_scl_crc24(&llr, 8)
            .expect("干净码字 CRC 应通过");
        assert_eq!(out, info);
    }

    #[test]
    fn ca_scl_crc11_clean_roundtrip() {
        let code = PolarCode::new(111, 512);
        let info = payload(100);
        let cw = code.encode_crc11(&info);
        let llr: Vec<f32> = cw
            .iter()
            .map(|&b| if b == 0 { 8.0 } else { -8.0 })
            .collect();
        let out = code
            .decode_scl_crc11(&llr, 8)
            .expect("干净码字 CRC11 应通过");
        assert_eq!(out, info);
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
