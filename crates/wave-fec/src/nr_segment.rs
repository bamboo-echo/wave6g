//! 38.212 5.2.2 码块分段（DL-SCH 形状）。
//!
//! 输入是**已经加过 TB CRC24A** 的传输块。本层只负责：
//! - `B > Kcb` 时按 `Kcb-24` 分段并给每段加 CRC24B；
//! - 选择 lifting，把每段补 filler 到 `Kb*Z`；
//! - 解码后校验每段 CRC24B 并拼回传输块。
//!
//! 没有做 TB CRC24A 的添加、没有做 limited buffer / filler 在速率匹配里的跳过。

use crate::crc::{append_crc24b, check_crc24b};
use crate::nr::{BaseGraph, NrCode, select_lifting_kb};

/// 分段后的传输块。
pub struct TbSegmenter {
    bg: BaseGraph,
    kb: usize,
    c: usize,
    k_full: usize,
    z: usize,
    kcb: usize,
    payload_lens: Vec<usize>,
    filler: Vec<usize>,
    code: NrCode,
}

impl TbSegmenter {
    /// 按传输块长度 `b` 选段数、lifting 和 filler。
    ///
    /// # Panics
    ///
    /// `b == 0` 或超过该基图能承载的最大长度时 panic。
    #[must_use]
    pub fn new(bg: BaseGraph, b: usize) -> Self {
        assert!(b > 0, "传输块不能为空");
        // 38.212：BG1 Kcb=22*384，BG2 Kcb=10*384。
        let kcb = match bg {
            BaseGraph::Bg1 => 22 * 384,
            BaseGraph::Bg2 => 10 * 384,
        };
        let c = if b <= kcb {
            1
        } else {
            b.div_ceil(kcb - 24)
        };
        let k = if c == 1 {
            b
        } else {
            b.div_ceil(c) + 24
        };
        let kb = bg.kb_for(k);
        let (z, _) = select_lifting_kb(bg, k, kb);
        let k_full = kb * z;
        assert!(k_full >= k);

        // 尽量均分；前 b % c 段多 1 位。
        let base = b / c;
        let extra = b % c;
        let payload_lens: Vec<usize> = (0..c)
            .map(|r| base + usize::from(r < extra))
            .collect();
        let crc_len = if c > 1 { 24 } else { 0 };
        let filler: Vec<usize> = payload_lens
            .iter()
            .map(|&len| k_full - len - crc_len)
            .collect();
        let code = NrCode::new_with_kb(bg, z, kb);
        Self {
            bg,
            kb,
            c,
            k_full,
            z,
            kcb,
            payload_lens,
            filler,
            code,
        }
    }

    /// 基图。
    #[must_use]
    pub fn base_graph(&self) -> BaseGraph {
        self.bg
    }

    /// 码块数 `C`。
    #[must_use]
    pub fn c(&self) -> usize {
        self.c
    }

    /// 本传输块使用的 `Kb`（BG2 小块会降到 6/8/9）。
    #[must_use]
    pub fn kb(&self) -> usize {
        self.kb
    }

    /// 每段的 lifting `Z`（所有段共用）。
    #[must_use]
    pub fn z(&self) -> usize {
        self.z
    }

    /// 分段门限 `Kcb`。
    #[must_use]
    pub fn kcb(&self) -> usize {
        self.kcb
    }

    /// 每段编码前的信息位长度 `Kb*Z`。
    #[must_use]
    pub fn k_full(&self) -> usize {
        self.k_full
    }

    /// 每段速率匹配前的码字长度 `N`。
    #[must_use]
    pub fn n(&self) -> usize {
        self.code.n()
    }

    /// 第 `r` 段实际承载的传输块位数。
    #[must_use]
    pub fn payload_len(&self, r: usize) -> usize {
        self.payload_lens[r]
    }

    /// 第 `r` 段前面的 filler 位数。
    #[must_use]
    pub fn filler(&self, r: usize) -> usize {
        self.filler[r]
    }

    /// 每段是否带 CRC24B。
    #[must_use]
    pub fn has_block_crc(&self) -> bool {
        self.c > 1
    }

    /// 把传输块切成每段的 `Kb*Z` 信息位：`[filler][payload][CRC24B]`。
    ///
    /// # Panics
    ///
    /// `tb.len()` 与构造时的 `b` 不同时 panic。
    #[must_use]
    pub fn segment(&self, tb: &[u8]) -> Vec<Vec<u8>> {
        let b: usize = self.payload_lens.iter().sum();
        assert_eq!(tb.len(), b, "传输块长度与构造时不一致");
        let mut out = Vec::with_capacity(self.c);
        let mut cursor = 0;
        for r in 0..self.c {
            let len = self.payload_lens[r];
            let mut info = vec![0u8; self.k_full];
            let start = self.filler[r];
            info[start..start + len].copy_from_slice(&tb[cursor..cursor + len]);
            cursor += len;
            if self.has_block_crc() {
                let framed = append_crc24b(&tb[cursor - len..cursor]);
                info[start + len..start + len + 24].copy_from_slice(&framed[len..]);
            }
            out.push(info);
        }
        out
    }

    /// 分段并 LDPC 编码，返回每段的完整码字。
    ///
    /// # Panics
    ///
    /// `tb.len()` 与构造时的 `b` 不同时 panic。
    #[must_use]
    pub fn encode(&self, tb: &[u8]) -> Vec<Vec<u8>> {
        self.segment(tb)
            .iter()
            .map(|info| self.code.encode(info))
            .collect()
    }

    /// 分段、编码并按每段 `E` 做带 filler 跳过与 limited buffer 的速率匹配。
    ///
    /// # Panics
    ///
    /// `e_per_block.len() != C` 或传输块长度不对时 panic。
    #[must_use]
    pub fn encode_rate_matched(
        &self,
        tb: &[u8],
        e_per_block: &[usize],
        rv: usize,
        qm: usize,
        ncb: usize,
    ) -> Vec<Vec<u8>> {
        assert_eq!(e_per_block.len(), self.c, "每段的 E 个数必须等于 C");
        self.encode(tb)
            .iter()
            .enumerate()
            .map(|(r, cw)| self.code.rate_match_limited(cw, self.filler[r], e_per_block[r], rv, qm, ncb))
            .collect()
    }

    /// 软解速率匹配、LDPC 解码、CRC24B 校验后重组传输块。
    ///
    /// `llrs[r]` 是第 `r` 段长度 `E_r` 的 LLR；`ncb` 与编码端一致。
    #[must_use]
    pub fn decode_rate_matched(
        &self,
        llrs: &[Vec<f32>],
        e_per_block: &[usize],
        rv: usize,
        qm: usize,
        ncb: usize,
        iters: usize,
    ) -> Option<Vec<u8>> {
        if llrs.len() != self.c || e_per_block.len() != self.c {
            return None;
        }
        let mut tb = Vec::new();
        for (r, llr) in llrs.iter().enumerate() {
            if llr.len() != e_per_block[r] {
                return None;
            }
            let full = self.code.rate_dematch_limited(
                llr,
                e_per_block[r],
                rv,
                qm,
                ncb,
                self.filler[r],
            );
            let result = self.code.decode_f32(&full, iters);
            if !result.converged {
                return None;
            }
            let start = self.filler[r];
            let len = self.payload_lens[r];
            if self.has_block_crc() {
                let end = start + len + 24;
                if end > result.bits.len() || !check_crc24b(&result.bits[start..end]) {
                    return None;
                }
            }
            tb.extend_from_slice(&result.bits[start..start + len]);
        }
        Some(tb)
    }

    /// 解码每段完整码字的 LLR，校验 CRC24B 后拼回传输块。
    ///
    /// 任一段 CRC 失败、或 LLR 长度不对时返回 `None`。
    #[must_use]
    pub fn decode(&self, llrs: &[Vec<f32>], iters: usize) -> Option<Vec<u8>> {
        if llrs.len() != self.c {
            return None;
        }
        let mut tb = Vec::new();
        for (r, llr) in llrs.iter().enumerate() {
            if llr.len() != self.n() {
                return None;
            }
            let result = self.code.decode_f32(llr, iters);
            // 不收敛时不能只看 CRC：全零帧的 CRC24B 余数也是 0，会假通过。
            if !result.converged {
                return None;
            }
            let start = self.filler[r];
            let len = self.payload_lens[r];
            if self.has_block_crc() {
                let end = start + len + 24;
                if end > result.bits.len() || !check_crc24b(&result.bits[start..end]) {
                    return None;
                }
            }
            tb.extend_from_slice(&result.bits[start..start + len]);
        }
        Some(tb)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn payload(n: usize) -> Vec<u8> {
        (0..n).map(|i| u8::from((i * 7 + 3) % 11 < 5)).collect()
    }

    fn clean_llr(cw: &[u8]) -> Vec<f32> {
        cw.iter().map(|&b| if b == 0 { 4.0 } else { -4.0 }).collect()
    }

    #[test]
    fn small_tb_is_one_block_without_crc24b() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 500);
        assert_eq!(seg.c(), 1);
        assert!(!seg.has_block_crc());
        assert_eq!(seg.z(), 24);
        assert_eq!(seg.k_full(), 528);
        assert_eq!(seg.filler(0), 28);
        let tb = payload(500);
        let blocks = seg.segment(&tb);
        assert_eq!(blocks.len(), 1);
        assert_eq!(&blocks[0][28..], &tb[..]);
    }

    #[test]
    fn large_tb_splits_and_crc_decodes() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 9000);
        assert_eq!(seg.c(), 2);
        assert!(seg.has_block_crc());
        assert_eq!(seg.z(), 208);
        assert_eq!(seg.n(), 68 * 208);
        assert_eq!(seg.payload_len(0), 4500);
        assert_eq!(seg.payload_len(1), 4500);
        let tb = payload(9000);
        let cws = seg.encode(&tb);
        assert_eq!(cws.len(), 2);
        let llrs: Vec<Vec<f32>> = cws.iter().map(|cw| clean_llr(cw)).collect();
        let out = seg.decode(&llrs, 20).expect("干净码字应通过 CRC24B");
        assert_eq!(out, tb);
    }

    #[test]
    fn bg2_small_blocks_use_reduced_kb() {
        for (b, kb, z, n) in [
            (100usize, 6usize, 18usize, 864usize),
            (300, 8, 40, 2000),
            (600, 9, 72, 3672),
            (800, 10, 80, 4160),
        ] {
            let seg = TbSegmenter::new(BaseGraph::Bg2, b);
            assert_eq!(seg.kb(), kb, "b={b}");
            assert_eq!(seg.z(), z, "b={b}");
            assert_eq!(seg.n(), n, "b={b}");
            let tb = payload(b);
            let cw = &seg.encode(&tb)[0];
            assert!(seg.code.syndrome_ok(cw), "b={b} 编码不满足 H·c=0");
            let out = seg
                .decode(&[clean_llr(cw)], 20)
                .expect("小码块应能解码");
            assert_eq!(out, tb, "b={b}");
        }
    }

    #[test]
    fn rate_matched_small_tb_repeats_over_filler() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 500);
        let tb = payload(500);
        let e = [2000usize];
        let ncb = seg.n() - 2 * seg.z();
        let cws = seg.encode_rate_matched(&tb, &e, 0, 2, ncb);
        let llrs: Vec<Vec<f32>> = cws
            .iter()
            .map(|cw| {
                cw.iter()
                    .map(|&b| if b == 0 { 4.0 } else { -4.0 })
                    .collect()
            })
            .collect();
        let out = seg
            .decode_rate_matched(&llrs, &e, 0, 2, ncb, 20)
            .expect("带 filler 跳过的速率匹配应可解");
        assert_eq!(out, tb);
    }

    #[test]
    fn rate_matched_large_tb_with_limited_buffer() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 9000);
        let tb = payload(9000);
        let e = [8000usize, 8000];
        let ncb = 8000usize;
        let cws = seg.encode_rate_matched(&tb, &e, 0, 2, ncb);
        let llrs: Vec<Vec<f32>> = cws
            .iter()
            .map(|cw| {
                cw.iter()
                    .map(|&b| if b == 0 { 4.0 } else { -4.0 })
                    .collect()
            })
            .collect();
        let out = seg
            .decode_rate_matched(&llrs, &e, 0, 2, ncb, 20)
            .expect("8000 位软缓冲应足够");
        assert_eq!(out, tb);
    }

    #[test]
    fn too_small_limited_buffer_fails_crc() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 9000);
        let tb = payload(9000);
        let e = [1000usize, 1000];
        let ncb = 1000usize;
        let cws = seg.encode_rate_matched(&tb, &e, 0, 2, ncb);
        let llrs: Vec<Vec<f32>> = cws
            .iter()
            .map(|cw| {
                cw.iter()
                    .map(|&b| if b == 0 { 4.0 } else { -4.0 })
                    .collect()
            })
            .collect();
        assert!(
            seg.decode_rate_matched(&llrs, &e, 0, 2, ncb, 20)
                .is_none(),
            "1000 位缓冲丢掉了太多系统位，应拒绝"
        );
    }

    #[test]
    fn decode_rejects_wrong_llr_length() {
        let seg = TbSegmenter::new(BaseGraph::Bg1, 9000);
        let tb = payload(9000);
        let cws = seg.encode(&tb);
        let llrs: Vec<Vec<f32>> = cws.iter().map(|cw| clean_llr(cw)).collect();
        let mut bad = llrs;
        bad[0].pop();
        assert!(seg.decode(&bad, 20).is_none());
        assert!(seg.decode(&llrs_placeholder(), 20).is_none());
    }

    fn llrs_placeholder() -> Vec<Vec<f32>> {
        vec![Vec::new(), Vec::new()]
    }

    #[test]
    fn small_tb_roundtrip_without_crc() {
        let seg = TbSegmenter::new(BaseGraph::Bg2, 1200);
        assert_eq!(seg.c(), 1);
        let tb = payload(1200);
        let cw = &seg.encode(&tb)[0];
        let out = seg.decode(&[clean_llr(cw)], 20).expect("解码应成功");
        assert_eq!(out, tb);
    }
}
