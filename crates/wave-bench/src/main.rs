//! `wave-bench`：把切片读数打成 CSV，方便逐行复算。
//!
//! 用法：
//!
//! ```text
//! wave-bench ldpc
//! wave-bench ftn
//! wave-bench all
//! ```

use std::time::Instant;

use wave_core::{Complex32, Rng, add_awgn};
use wave_fec::{
    BaseGraph, BatchScratch, K, N, decode_batch_f32, decode_batch_i8, decode_f32, decode_i8, encode,
    rate, syndrome_ok,
};
use wave_ftn::{AMP, FtnConfig, bit_errors, cancel_isi, correlate, modulate};
use wave_link::{Estimator, Link, LinkConfig};
use wave_ofdm::{Modulation, Tap};
use wave_simd::{Avx2Scratch, decode_batch_i8_fast};

fn main() {
    let mode = std::env::args().nth(1).unwrap_or_else(|| "all".to_string());
    match mode.as_str() {
        "ldpc" => ldpc(),
        "nr" => nr(),
        "nr_segment" => nr_segment(),
        "nr_lbrm" => nr_lbrm(),
        "nrber" => nrber(),
        "nrber_i8" => nrber_i8(),
        "polar" => polar(),
        "polarber" => polarber(),
        "polar_list" => polar_list(),
        "nr_batch" => nr_batch(),
        "nr_i8" => nr_i8(),
        "scratch" => scratch_ab(),
        "ofdm" => ofdm(),
        "ofdm_pilot" => ofdm_pilot(),
        "nr_e2e" => nr_e2e(),
        "nr_e2e_blocks" => nr_e2e_blocks(),
        "harq" => harq(),
        "ftn" => ftn(),
        "all" => {
            ldpc();
            ftn();
        }
        other => {
            eprintln!(
                "未知模式 {other}，可选 ldpc / nr / nr_segment / nr_e2e / nr_e2e_blocks / harq / ftn / all"
            );
            std::process::exit(2);
        }
    }
}

fn scratch_ab() {
    let info: Vec<u8> = (0..K).map(|i| ((i * 7 + 3) % 5 < 2) as u8).collect();
    let codeword = encode(&info);
    assert!(syndrome_ok(&codeword));
    let clean_i8: Vec<i8> = codeword
        .iter()
        .map(|&bit| if bit == 0 { 16 } else { -16 })
        .collect();
    let batch = 16usize;
    let llrs: Vec<Vec<i8>> = (0..batch).map(|_| clean_i8.clone()).collect();
    let rounds = 100usize;

    let mut scratch = Avx2Scratch::new();
    let mut sink = 0usize;
    for _ in 0..10 {
        let out = scratch.decode_i8(&llrs, 20);
        sink += out.converged.iter().filter(|&&c| c).count();
    }
    for _ in 0..10 {
        let res = decode_batch_i8_fast(&llrs, 20);
        sink += res.iter().filter(|r| r.converged).count();
    }

    for trial in 0..5 {
        let start = Instant::now();
        for _ in 0..rounds {
            let res = decode_batch_i8_fast(&llrs, 20);
            sink += res.iter().filter(|r| r.converged).count();
        }
        let alloc = start.elapsed();

        let start = Instant::now();
        for _ in 0..rounds {
            let out = scratch.decode_i8(&llrs, 20);
            sink += out.converged.iter().filter(|&&c| c).count();
        }
        let reuse = start.elapsed();

        let codewords = rounds * batch;
        println!(
            "scratch,trial={trial},alloc_us_per_cw={:.3},scratch_us_per_cw={:.3},sink={sink}",
            alloc.as_secs_f64() * 1e6 / codewords as f64,
            reuse.as_secs_f64() * 1e6 / codewords as f64
        );
    }
}

fn nr_lbrm() {
    use wave_fec::{BaseGraph, TbSegmenter};

    let cases: [(BaseGraph, usize, Vec<usize>, usize); 3] = [
        (BaseGraph::Bg1, 500, vec![2000], 1632 - 48),
        (BaseGraph::Bg1, 9000, vec![8000, 8000], 8000),
        (BaseGraph::Bg2, 8000, vec![9000, 9000, 9000], 12000),
    ];
    for (bg, b, e, ncb) in cases {
        let seg = TbSegmenter::new(bg, b);
        let tb: Vec<u8> = (0..b).map(|i| u8::from((i * 7 + 3) % 11 < 5)).collect();
        let rounds = 50usize;
        let start = Instant::now();
        for _ in 0..rounds {
            let _ = seg.encode_rate_matched(&tb, &e, 0, 2, ncb);
        }
        let encode = start.elapsed().as_secs_f64() / rounds as f64;

        let cws = seg.encode_rate_matched(&tb, &e, 0, 2, ncb);
        let llrs: Vec<Vec<f32>> = cws
            .iter()
            .map(|cw| {
                cw.iter()
                    .map(|&bit| if bit == 0 { 4.0 } else { -4.0 })
                    .collect()
            })
            .collect();
        let start = Instant::now();
        let mut ok = true;
        for _ in 0..rounds {
            ok &= seg
                .decode_rate_matched(&llrs, &e, 0, 2, ncb, 20)
                .as_deref()
                == Some(tb.as_slice());
        }
        let decode = start.elapsed().as_secs_f64() / rounds as f64;
        println!(
            "nr_lbrm,bg={bg:?},tb={b},c={},z={},ncb={ncb},e0={},encode_us={:.1},decode_us={:.1},encode_mbps={:.1},decode_mbps={:.1},ok={}",
            seg.c(),
            seg.z(),
            e[0],
            encode * 1e6,
            decode * 1e6,
            b as f64 / encode / 1e6,
            b as f64 / decode / 1e6,
            u8::from(ok)
        );
    }
}

fn nr_segment() {
    use wave_fec::{BaseGraph, TbSegmenter};

    let cases = [
        (BaseGraph::Bg1, 500usize),
        (BaseGraph::Bg1, 9000),
        (BaseGraph::Bg2, 100),
        (BaseGraph::Bg2, 300),
        (BaseGraph::Bg2, 600),
        (BaseGraph::Bg2, 1200),
        (BaseGraph::Bg2, 8000),
    ];
    for (bg, b) in cases {
        let seg = TbSegmenter::new(bg, b);
        let tb: Vec<u8> = (0..b).map(|i| u8::from((i * 7 + 3) % 11 < 5)).collect();
        let rounds = 100usize;
        let start = Instant::now();
        for _ in 0..rounds {
            let _ = seg.encode(&tb);
        }
        let encode = start.elapsed().as_secs_f64() / rounds as f64;

        let cws = seg.encode(&tb);
        let llrs: Vec<Vec<f32>> = cws
            .iter()
            .map(|cw| {
                cw.iter()
                    .map(|&bit| if bit == 0 { 4.0 } else { -4.0 })
                    .collect()
            })
            .collect();
        let start = Instant::now();
        let mut ok = true;
        for _ in 0..rounds {
            ok &= seg.decode(&llrs, 20).as_deref() == Some(tb.as_slice());
        }
        let decode = start.elapsed().as_secs_f64() / rounds as f64;
        println!(
            "nr_segment,bg={bg:?},tb={b},kb={},c={},z={},k_full={},n={},filler0={},encode_us={:.1},decode_us={:.1},encode_mbps={:.1},decode_mbps={:.1},ok={}",
            seg.kb(),
            seg.c(),
            seg.z(),
            seg.k_full(),
            seg.n(),
            seg.filler(0),
            encode * 1e6,
            decode * 1e6,
            b as f64 / encode / 1e6,
            b as f64 / decode / 1e6,
            u8::from(ok)
        );
    }
}

fn nr() {
    use wave_fec::{BaseGraph, NrCode};

    for (bg, z) in [
        (BaseGraph::Bg1, 384usize),
        (BaseGraph::Bg1, 208),
        (BaseGraph::Bg2, 384),
        (BaseGraph::Bg2, 56),
    ] {
        let code = NrCode::new(bg, z);
        let info_bits: Vec<u8> = (0..code.k())
            .map(|i| u8::from((i * 7 + 3) % 5 < 2))
            .collect();
        let cw = code.encode(&info_bits);
        assert!(code.syndrome_ok(&cw));

        let encode_rounds = 200usize;
        let start = Instant::now();
        let mut sink = 0u64;
        for _ in 0..encode_rounds {
            let out = code.encode(&info_bits);
            sink ^= u64::from(out[0]);
        }
        let enc = start.elapsed();
        println!(
            "nr,encode,bg={bg:?},z={z},k={},n={},rate={:.3},cw_per_s={:.1},kbps={:.1},sink={sink}",
            code.k(),
            code.n(),
            code.rate(),
            encode_rounds as f64 / enc.as_secs_f64(),
            (encode_rounds * code.k()) as f64 / enc.as_secs_f64() / 1e3
        );

        let llr: Vec<f32> = cw
            .iter()
            .map(|&b| if b == 0 { 8.0 } else { -8.0 })
            .collect();
        let decode_rounds = 20usize;
        let start = Instant::now();
        let mut converged = 0usize;
        let mut iters = 0usize;
        for _ in 0..decode_rounds {
            let out = code.decode_f32(&llr, 20);
            if out.converged {
                converged += 1;
            }
            iters = out.iterations;
        }
        let dec = start.elapsed();
        println!(
            "nr,decode_f32,bg={bg:?},z={z},cw_per_s={:.1},us_per_cw={:.1},nbps={:.1},iters={iters},converged={converged}",
            decode_rounds as f64 / dec.as_secs_f64(),
            dec.as_secs_f64() * 1e6 / decode_rounds as f64,
            (decode_rounds * code.n()) as f64 / dec.as_secs_f64() / 1e6
        );
    }
}

fn nrber() {
    use wave_core::Rng;
    use wave_fec::{BaseGraph, NrCode};

    for (bg, z) in [(BaseGraph::Bg1, 384usize), (BaseGraph::Bg2, 384)] {
        let code = NrCode::new(bg, z);
        let zeros = vec![0u8; code.k()];
        let cw = code.encode(&zeros);
        assert!(code.syndrome_ok(&cw));
        let rounds = 50usize;
        for ebn0_db in [-1.0f64, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0] {
            let rate = f64::from(code.rate());
            let sigma = (1.0 / (2.0 * rate * 10f64.powf(ebn0_db / 10.0))).sqrt();
            let mut rng = Rng::new(0x5eed_1234);
            let mut errors = 0usize;
            let mut failed = 0usize;
            let mut iter_sum = 0usize;
            for _ in 0..rounds {
                let llr: Vec<f32> = (0..code.n())
                    .map(|_| {
                        let y = 1.0 + sigma * rng.gaussian();
                        (2.0 * y / (sigma * sigma)) as f32
                    })
                    .collect();
                let out = code.decode_f32(&llr, 20);
                errors += out.bits.iter().filter(|&&b| b != 0).count();
                if !out.converged {
                    failed += 1;
                }
                iter_sum += out.iterations;
            }
            println!(
                "nrber,bg={bg:?},z={z},rate={:.3},ebn0_db={ebn0_db:.1},ber={:.3e},fer={:.3},avg_iters={:.1},bits={}",
                rate,
                errors as f64 / (rounds * code.n()) as f64,
                failed as f64 / rounds as f64,
                iter_sum as f64 / rounds as f64,
                rounds * code.n()
            );
        }
    }
}

fn nrber_i8() {
    use wave_core::Rng;
    use wave_fec::{BaseGraph, NrCode};

    for (bg, z) in [(BaseGraph::Bg1, 384usize), (BaseGraph::Bg2, 384)] {
        let code = NrCode::new(bg, z);
        let zeros = vec![0u8; code.k()];
        let cw = code.encode(&zeros);
        assert!(code.syndrome_ok(&cw));
        let rounds = 50usize;
        for ebn0_db in [-1.0f64, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0] {
            let rate = f64::from(code.rate());
            let sigma = (1.0 / (2.0 * rate * 10f64.powf(ebn0_db / 10.0))).sqrt();
            let mut rng = Rng::new(0x5eed_1234);
            let mut e32 = 0usize;
            let mut f32_fail = 0usize;
            let mut e8 = 0usize;
            let mut f8_fail = 0usize;
            let mut iter8 = 0usize;
            for _ in 0..rounds {
                let llr: Vec<f32> = (0..code.n())
                    .map(|_| {
                        let y = 1.0 + sigma * rng.gaussian();
                        (2.0 * y / (sigma * sigma)) as f32
                    })
                    .collect();
                let out32 = code.decode_f32(&llr, 20);
                e32 += out32.bits.iter().filter(|&&b| b != 0).count();
                if !out32.converged {
                    f32_fail += 1;
                }

                let llr8: Vec<i8> = llr
                    .iter()
                    .map(|&v| {
                        #[allow(clippy::cast_possible_truncation)]
                        {
                            (v * 8.0).round().clamp(-127.0, 127.0) as i8
                        }
                    })
                    .collect();
                let out8 = code.decode_i8(&llr8, 20);
                e8 += out8.bits.iter().filter(|&&b| b != 0).count();
                if !out8.converged {
                    f8_fail += 1;
                }
                iter8 += out8.iterations;
            }
            println!(
                "nrber_i8,bg={bg:?},z={z},rate={rate:.3},ebn0_db={ebn0_db:.1},ber_f32={:.3e},fer_f32={:.3},ber_i8={:.3e},fer_i8={:.3},avg_iters_i8={:.1},bits={}",
                e32 as f64 / (rounds * code.n()) as f64,
                f32_fail as f64 / rounds as f64,
                e8 as f64 / (rounds * code.n()) as f64,
                f8_fail as f64 / rounds as f64,
                iter8 as f64 / rounds as f64,
                rounds * code.n()
            );
        }
    }
}

fn polar_list() {
    use wave_core::Rng;
    use wave_fec::{PolarCode, check_crc24a};

    let (k, n, list) = (100usize, 512usize, 8usize);
    let code = PolarCode::new(k, n);
    let crc_code = PolarCode::new(k + 24, n);
    let crc11_code = PolarCode::new(k + 11, n);
    let mut rng = Rng::new(0x51c1_2345);

    for ebn0_db in [1.5f64, 2.0, 2.5, 3.0] {
        let ebn0 = 10f64.powf(ebn0_db / 10.0);
        let rate = k as f64 / n as f64;
        let sigma = (1.0 / (2.0 * rate * ebn0)).sqrt() as f32;
        let sigma2 = sigma * sigma;
        let codewords = 500usize;
        let mut sc_err = 0usize;
        let mut scl_err = 0usize;
        let mut scl_fail = 0usize;
        let mut ca_err = 0usize;
        let mut ca_fail = 0usize;
        let mut ca_sc_err = 0usize;
        let mut ca_sc_fail = 0usize;
        let mut ca11_err = 0usize;
        let mut ca11_fail = 0usize;
        let mut scl_time = 0.0f64;

        for _ in 0..codewords {
            let info: Vec<u8> = (0..k)
                .map(|_| u8::from(rng.next_u64() & 1 == 1))
                .collect();
            // 所有方案共用同一串噪声样本，长度按码字 n 截断，避免各方案各自抽噪声
            // 导致小样本下读数不可比。
            let noise: Vec<f32> = (0..n).map(|_| rng.gaussian_f32()).collect();
            let cw = code.encode(&info);
            let llr: Vec<f32> = cw
                .iter()
                .enumerate()
                .map(|(i, &b)| {
                    let x = if b == 0 { 1.0 } else { -1.0 };
                    let y = x + sigma * noise[i];
                    2.0 * y / sigma2
                })
                .collect();

            let sc = code.decode_sc(&llr);
            sc_err += sc.iter().zip(&info).filter(|(a, b)| a != b).count();

            let start = Instant::now();
            let scl = code.decode_scl(&llr, list);
            scl_time += start.elapsed().as_secs_f64();
            scl_err += scl.iter().zip(&info).filter(|(a, b)| a != b).count();
            if scl != info {
                scl_fail += 1;
            }

            let ca_cw = crc_code.encode_crc24(&info);
            let ca_llr: Vec<f32> = ca_cw
                .iter()
                .enumerate()
                .map(|(i, &b)| {
                    let x = if b == 0 { 1.0 } else { -1.0 };
                    let y = x + sigma * noise[i];
                    2.0 * y / sigma2
                })
                .collect();
            if let Some(out) = crc_code.decode_scl_crc24(&ca_llr, list) {
                ca_err += out.iter().zip(&info).filter(|(a, b)| a != b).count();
            } else {
                ca_fail += 1;
                ca_err += k;
            }

            // 同一 (k=124,n=512) 码的 SC：CRC 不通过就算整块错。
            let ca_sc_framed = crc_code.decode_sc(&ca_llr);
            if check_crc24a(&ca_sc_framed) {
                ca_sc_err += ca_sc_framed[..k]
                    .iter()
                    .zip(&info)
                    .filter(|(a, b)| a != b)
                    .count();
            } else {
                ca_sc_fail += 1;
                ca_sc_err += k;
            }

            let ca11_cw = crc11_code.encode_crc11(&info);
            let ca11_llr: Vec<f32> = ca11_cw
                .iter()
                .enumerate()
                .map(|(i, &b)| {
                    let x = if b == 0 { 1.0 } else { -1.0 };
                    let y = x + sigma * noise[i];
                    2.0 * y / sigma2
                })
                .collect();
            if let Some(out) = crc11_code.decode_scl_crc11(&ca11_llr, list) {
                ca11_err += out.iter().zip(&info).filter(|(a, b)| a != b).count();
            } else {
                ca11_fail += 1;
                ca11_err += k;
            }
        }
        println!(
            "polar_list,ebn0_db={ebn0_db:.1},k={k},n={n},list={list},sc_ber={:.3e},scl_ber={:.3e},scl_fer={:.3},ca_sc_ber={:.3e},ca_sc_fer={:.3},ca_scl_ber={:.3e},ca_scl_fer={:.3},ca11_scl_ber={:.3e},ca11_scl_fer={:.3},us_per_cw_scl={:.0},codewords={codewords}",
            sc_err as f64 / (codewords * k) as f64,
            scl_err as f64 / (codewords * k) as f64,
            scl_fail as f64 / codewords as f64,
            ca_sc_err as f64 / (codewords * k) as f64,
            ca_sc_fail as f64 / codewords as f64,
            ca_err as f64 / (codewords * k) as f64,
            ca_fail as f64 / codewords as f64,
            ca11_err as f64 / (codewords * k) as f64,
            ca11_fail as f64 / codewords as f64,
            scl_time * 1e6 / codewords as f64
        );
    }
}

fn polar() {
    use wave_fec::PolarCode;

    for (k, n) in [(100usize, 512usize), (256, 1024)] {
        let code = PolarCode::new(k, n);
        let payload: Vec<u8> = (0..k).map(|i| u8::from((i * 3 + 1) % 5 < 2)).collect();
        let cw = code.encode(&payload);
        let rounds = 2000usize;
        let start = Instant::now();
        let mut sink = 0u64;
        for _ in 0..rounds {
            let out = code.encode(&payload);
            sink ^= u64::from(out[0]);
        }
        let enc = start.elapsed();
        println!(
            "polar,encode,k={k},n={n},rate={:.3},cw_per_s={:.0},kbps={:.1},sink={sink}",
            k as f64 / n as f64,
            rounds as f64 / enc.as_secs_f64(),
            (rounds * k) as f64 / enc.as_secs_f64() / 1e3
        );

        let llr: Vec<f32> = cw
            .iter()
            .map(|&b| if b == 0 { 8.0 } else { -8.0 })
            .collect();
        let drounds = 200usize;
        let start = Instant::now();
        let mut ok = 0usize;
        for _ in 0..drounds {
            if code.decode_sc(&llr) == payload {
                ok += 1;
            }
        }
        let dec = start.elapsed();
        println!(
            "polar,decode_sc,k={k},n={n},cw_per_s={:.0},us_per_cw={:.2},nbps={:.1},ok={ok}",
            drounds as f64 / dec.as_secs_f64(),
            dec.as_secs_f64() * 1e6 / drounds as f64,
            (drounds * n) as f64 / dec.as_secs_f64() / 1e6
        );
    }
}

fn polarber() {
    use wave_core::Rng;
    use wave_fec::PolarCode;

    for (k, n) in [(100usize, 512usize), (256, 1024)] {
        let code = PolarCode::new(k, n);
        let rounds = 200usize;
        for ebn0_db in [0.0f64, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0] {
            let rate = k as f64 / n as f64;
            let sigma = (1.0 / (2.0 * rate * 10f64.powf(ebn0_db / 10.0))).sqrt();
            let mut rng = Rng::new(0x9012_3456);
            let mut errors = 0usize;
            let mut failed = 0usize;
            for _ in 0..rounds {
                let llr: Vec<f32> = (0..n)
                    .map(|_| {
                        let y = 1.0 + sigma * rng.gaussian();
                        (2.0 * y / (sigma * sigma)) as f32
                    })
                    .collect();
                let out = code.decode_sc(&llr);
                let e: usize = out.iter().map(|&b| usize::from(b != 0)).sum();
                errors += e;
                if e != 0 {
                    failed += 1;
                }
            }
            println!(
                "polarber,k={k},n={n},rate={rate:.3},ebn0_db={ebn0_db:.1},ber={:.3e},fer={:.3}",
                errors as f64 / (rounds * k) as f64,
                failed as f64 / rounds as f64
            );
        }
    }
}

fn nr_batch() {
    use wave_fec::{BaseGraph, NrCode};
    use wave_simd::{NrAvx2Scratch, NR_BATCH};

    for (bg, z) in [(BaseGraph::Bg1, 384usize), (BaseGraph::Bg2, 384)] {
        let code = NrCode::new(bg, z);
        let mut llrs = Vec::new();
        for b in 0..NR_BATCH {
            let payload: Vec<u8> = (0..code.k())
                .map(|i| u8::from((i * 7 + b * 3) % 5 < 2))
                .collect();
            let cw = code.encode(&payload);
            llrs.push(
                cw.iter()
                    .map(|&bit| if bit == 0 { 8.0f32 } else { -8.0 })
                    .collect::<Vec<f32>>(),
            );
        }

        let mut scratch = NrAvx2Scratch::new(bg, z);
        let out = scratch.decode_f32(&llrs, 20);
        for b in 0..NR_BATCH {
            let reference = code.decode_f32(&llrs[b], 20);
            assert_eq!(out.bits_of(b), reference.bits, "批 {b} 与单路不一致");
        }

        let rounds = 50usize;
        let start = Instant::now();
        for _ in 0..rounds {
            let _ = scratch.decode_f32(&llrs, 20);
        }
        let batch = start.elapsed();
        println!(
            "nr_batch,avx2,bg={bg:?},z={z},batch={NR_BATCH},rounds={rounds},us_per_batch={:.1},us_per_cw={:.1},nbps={:.1}",
            batch.as_secs_f64() * 1e6 / rounds as f64,
            batch.as_secs_f64() * 1e6 / (rounds * NR_BATCH) as f64,
            (rounds * NR_BATCH * code.n()) as f64 / batch.as_secs_f64() / 1e6
        );

        let scalar_rounds = 5usize;
        let start = Instant::now();
        for _ in 0..scalar_rounds {
            for llr in &llrs {
                let _ = code.decode_f32(llr, 20);
            }
        }
        let scalar = start.elapsed();
        println!(
            "nr_batch,scalar,bg={bg:?},z={z},rounds={scalar_rounds},us_per_batch={:.1},us_per_cw={:.1},nbps={:.1}",
            scalar.as_secs_f64() * 1e6 / scalar_rounds as f64,
            scalar.as_secs_f64() * 1e6 / (scalar_rounds * NR_BATCH) as f64,
            (scalar_rounds * NR_BATCH * code.n()) as f64 / scalar.as_secs_f64() / 1e6
        );
    }
}

fn nr_i8() {
    use wave_fec::{BaseGraph, NrCode};
    use wave_simd::{NrI8Scratch, NR_I8_BATCH};

    for (bg, z) in [(BaseGraph::Bg1, 384usize), (BaseGraph::Bg2, 384)] {
        let code = NrCode::new(bg, z);
        let n = code.n();
        let mut flat = vec![0i8; NR_I8_BATCH * n];
        for b in 0..NR_I8_BATCH {
            let payload: Vec<u8> = (0..code.k())
                .map(|i| u8::from((i * 7 + b * 3) % 5 < 2))
                .collect();
            let cw = code.encode(&payload);
            for v in 0..n {
                flat[b * n + v] = if cw[v] == 0 { 12 } else { -12 };
            }
        }

        let mut scratch = NrI8Scratch::new(bg, z);
        let out = scratch.decode_i8_flat(&flat, 20);
        for b in 0..NR_I8_BATCH {
            let scalar = code.decode_i8(&flat[b * n..(b + 1) * n], 20);
            assert_eq!(out.bits_of(b), scalar.bits, "批 {b} 与单路不一致");
        }

        let rounds = 50usize;
        let start = Instant::now();
        for _ in 0..rounds {
            let _ = scratch.decode_i8_flat(&flat, 20);
        }
        let batch = start.elapsed();
        println!(
            "nr_i8,avx2,bg={bg:?},z={z},batch={NR_I8_BATCH},rounds={rounds},us_per_batch={:.1},us_per_cw={:.1},nbps={:.1}",
            batch.as_secs_f64() * 1e6 / rounds as f64,
            batch.as_secs_f64() * 1e6 / (rounds * NR_I8_BATCH) as f64,
            (rounds * NR_I8_BATCH * n) as f64 / batch.as_secs_f64() / 1e6
        );

        let scalar_rounds = 5usize;
        let start = Instant::now();
        for _ in 0..scalar_rounds {
            for b in 0..NR_I8_BATCH {
                let _ = code.decode_i8(&flat[b * n..(b + 1) * n], 20);
            }
        }
        let scalar = start.elapsed();
        println!(
            "nr_i8,scalar,bg={bg:?},z={z},rounds={scalar_rounds},us_per_batch={:.1},us_per_cw={:.1},nbps={:.1}",
            scalar.as_secs_f64() * 1e6 / scalar_rounds as f64,
            scalar.as_secs_f64() * 1e6 / (scalar_rounds * NR_I8_BATCH) as f64,
            (scalar_rounds * NR_I8_BATCH * n) as f64 / scalar.as_secs_f64() / 1e6
        );
    }
}

fn ofdm_pilot() {
    use wave_core::Rng;
    use wave_ofdm::{CombPilots, Tap};

    let frame = CombPilots::new(64, 16, 4, 4);
    let bins = frame.data_symbols();
    let taps = [
        Tap {
            delay: 0,
            gain: Complex32::new(1.0, 0.0),
        },
        Tap {
            delay: 3,
            gain: Complex32::new(0.5, -0.2),
        },
    ];
    let mut rng = Rng::new(0x0fde_5678);
    let mut state = 0x9e37_79b9u32;
    let frames = 400usize;
    for ebn0_db in [4.0f64, 6.0, 8.0, 10.0] {
        let ebn0 = 10f64.powf(ebn0_db / 10.0);
        let sigma2 = (1.0 / (2.0 * ebn0)) as f32;
        let sigma = (sigma2 / 2.0).sqrt();
        let mut err_est = 0usize;
        let mut err_genie = 0usize;
        let mut err_raw = 0usize;
        for _ in 0..frames {
            let bits: Vec<u8> = (0..2 * bins)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 17;
                    state ^= state << 5;
                    u8::from((state >> 31) & 1 == 1)
                })
                .collect();
            let symbols = {
                let mut s = Vec::with_capacity(bins);
                for b in bits.chunks_exact(2) {
                    let re = if b[0] == 0 { 1.0 } else { -1.0 };
                    let im = if b[1] == 0 { 1.0 } else { -1.0 };
                    s.push(Complex32::new(re, im).scale(std::f32::consts::FRAC_1_SQRT_2));
                }
                s
            };
            let tx = frame.modulate(&symbols);
            let rx: Vec<_> = tx
                .iter()
                .map(|symbol| {
                    let mut s = frame.ofdm().pass_channel(symbol, &taps);
                    add_awgn(&mut s, sigma, &mut rng);
                    s
                })
                .collect();
            let grids = frame.demodulate(&rx);
            let estimate = frame.estimate(&grids);
            let out = frame.equalize(&grids, &estimate);
            err_est += hard_error(&out, &bits);
            let genie = frame.genie_estimate(&taps, sigma2);
            let out = frame.equalize(&grids, &genie);
            err_genie += hard_error(&out, &bits);
            let raw: Vec<Complex32> = grids
                .iter()
                .flat_map(|g| frame.data_bins().iter().map(|&b| g[b - 1]))
                .collect();
            err_raw += hard_error(&raw, &bits);
        }
        let total = frames * 2 * bins;
        println!(
            "ofdm_pilot,mod=Qpsk,fft=64,cp=16,spacing=4,symbols=4,pilot_overhead={:.1}%,ebn0_db={ebn0_db:.0},ber_est={:.3e},ber_genie={:.3e},ber_raw={:.3e},bits={total}",
            (frame.pilot_bins().len() as f64 / 63.0) * 100.0,
            err_est as f64 / total as f64,
            err_genie as f64 / total as f64,
            err_raw as f64 / total as f64
        );
    }
}

fn hard_error(symbols: &[Complex32], bits: &[u8]) -> usize {
    symbols
        .iter()
        .flat_map(|s| [u8::from(s.re < 0.0), u8::from(s.im < 0.0)])
        .zip(bits)
        .filter(|&(a, b)| a != *b)
        .count()
}

fn ofdm() {
    use wave_core::Rng;
    use wave_ofdm::{Modulation, Ofdm, Tap, demap_llr, map_bits};

    let ofdm = Ofdm::new(64, 16);
    let bins = ofdm.bins().len();
    let mut rng = Rng::new(0x0fde_1234);
    let mut state = 0x9e37_79b9u32;

    for m in [Modulation::Qpsk, Modulation::Qam16, Modulation::Qam64] {
        let bps = m.bits_per_symbol();
        for ebn0_db in [2.0f64, 4.0, 6.0, 8.0, 10.0] {
            let ebn0 = 10f64.powf(ebn0_db / 10.0);
            let sigma2 = (1.0 / (bps as f64 * ebn0)) as f32;
            let sigma = (sigma2 / 2.0).sqrt();
            let frames = 50usize;
            let bits_per_frame = bps * bins;
            let mut errors = 0usize;
            for _ in 0..frames {
                let bits: Vec<u8> = (0..bits_per_frame)
                    .map(|_| {
                        state ^= state << 13;
                        state ^= state >> 17;
                        state ^= state << 5;
                        u8::from((state >> 31) & 1 == 1)
                    })
                    .collect();
                let symbols = map_bits(&bits, m);
                let mut time = ofdm.modulate(&symbols);
                add_awgn(&mut time, sigma, &mut rng);
                let back = ofdm.demodulate(&time);
                let llr = demap_llr(&back, sigma2, m);
                errors += bits
                    .iter()
                    .zip(&llr)
                    .filter(|&(b, l)| (*b == 0) != (*l >= 0.0))
                    .count();
            }
            println!(
                "ofdm_uncoded,mod={m:?},fft={},cp={},bins={bins},ebn0_db={ebn0_db:.0},ber={:.3e},bits={}",
                ofdm.n(),
                ofdm.cp(),
                errors as f64 / (frames * bits_per_frame) as f64,
                frames * bits_per_frame
            );
        }
    }

    // 两径、延迟 3（< CP=16），已知信道迫零均衡。
    let taps = [
        Tap {
            delay: 0,
            gain: Complex32::new(1.0, 0.0),
        },
        Tap {
            delay: 3,
            gain: Complex32::new(0.5, -0.2),
        },
    ];
    for ebn0_db in [2.0f64, 4.0, 6.0] {
        let ebn0 = 10f64.powf(ebn0_db / 10.0);
        let sigma2 = (1.0 / (2.0 * ebn0)) as f32;
        let sigma = (sigma2 / 2.0).sqrt();
        let frames = 50usize;
        let bits_per_frame = 2 * bins;
        let mut errors = 0usize;
        for _ in 0..frames {
            let bits: Vec<u8> = (0..bits_per_frame)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 17;
                    state ^= state << 5;
                    u8::from((state >> 31) & 1 == 1)
                })
                .collect();
            let symbols = map_bits(&bits, Modulation::Qpsk);
            let time = ofdm.modulate(&symbols);
            let mut received = ofdm.pass_channel(&time, &taps);
            add_awgn(&mut received, sigma, &mut rng);
            let back = ofdm.demodulate_equalized(&received, &taps);
            let llr = demap_llr(&back, sigma2, Modulation::Qpsk);
            errors += bits
                .iter()
                .zip(&llr)
                .filter(|&(b, l)| (*b == 0) != (*l >= 0.0))
                .count();
        }
        println!(
            "ofdm_multipath,mod=Qpsk,taps=2,delay=3,cp=16,ebn0_db={ebn0_db:.0},ber={:.3e},bits={}",
            errors as f64 / (frames * bits_per_frame) as f64,
            frames * bits_per_frame
        );
    }

    // 编码链路：自造 4×8 LDPC（K=128,N=256） + QPSK + 一个 256 点 OFDM 符号。
    let code_ofdm = Ofdm::with_bins(256, 64, (1..=128).collect());
    for ebn0_db in [2.0f64, 3.0, 4.0, 5.0] {
        let ebn0 = 10f64.powf(ebn0_db / 10.0);
        // 码率 1/2、QPSK：Es = R * bits_per_symbol * Eb = Eb，所以 Es/N0 = Eb/N0。
        let sigma2 = (1.0 / ebn0) as f32;
        let sigma = (sigma2 / 2.0).sqrt();
        let codewords = 200usize;
        let mut errors = 0usize;
        let mut failed = 0usize;
        for _ in 0..codewords {
            let info: Vec<u8> = (0..K)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 17;
                    state ^= state << 5;
                    u8::from((state >> 31) & 1 == 1)
                })
                .collect();
            let cw = encode(&info);
            let symbols = map_bits(&cw, Modulation::Qpsk);
            let mut time = code_ofdm.modulate(&symbols);
            add_awgn(&mut time, sigma, &mut rng);
            let back = code_ofdm.demodulate(&time);
            let llr = demap_llr(&back, sigma2, Modulation::Qpsk);
            let out = decode_f32(&llr, 20);
            errors += out.bits[..K]
                .iter()
                .zip(&info)
                .filter(|(a, b)| a != b)
                .count();
            if out.bits[..K] != info[..] {
                failed += 1;
            }
        }
        println!(
            "ofdm_coded,code=ldpc4x8,mod=Qpsk,fft=256,cp=64,ebn0_db={ebn0_db:.0},ber={:.3e},fer={:.3},codewords={codewords}",
            errors as f64 / (codewords * K) as f64,
            failed as f64 / codewords as f64
        );
    }
}

fn ldpc() {
    let mut rng = Rng::new(0x5EED);
    let mut info = vec![0u8; K];
    for (i, bit) in info.iter_mut().enumerate() {
        *bit = ((i * 7 + 3) % 5 < 2) as u8;
    }
    let codeword = encode(&info);
    assert!(syndrome_ok(&codeword));

    let encode_rounds = 20_000usize;
    let start = Instant::now();
    let mut sink = 0u64;
    for _ in 0..encode_rounds {
        let cw = encode(&info);
        sink ^= u64::from(cw[0]);
    }
    let enc = start.elapsed();
    println!(
        "ldpc,encode,codewords={encode_rounds},us_per_cw={:.2},mbps={:.2},sink={sink}",
        enc.as_secs_f64() * 1e6 / encode_rounds as f64,
        (encode_rounds * N) as f64 / enc.as_secs_f64() / 1e6
    );

    let clean_llr: Vec<f32> = codeword
        .iter()
        .map(|&bit| if bit == 0 { 8.0 } else { -8.0 })
        .collect();
    let clean_i8: Vec<i8> = codeword
        .iter()
        .map(|&bit| if bit == 0 { 16 } else { -16 })
        .collect();

    let decode_rounds = 1_000usize;
    let start = Instant::now();
    let mut converged = 0usize;
    for _ in 0..decode_rounds {
        if decode_f32(&clean_llr, 20).converged {
            converged += 1;
        }
    }
    let dec = start.elapsed();
    let single_f32_mbps = (decode_rounds * N) as f64 / dec.as_secs_f64() / 1e6;
    println!(
        "ldpc,decode_f32,codewords={decode_rounds},us_per_cw={:.2},mbps={single_f32_mbps:.2},converged={converged}",
        dec.as_secs_f64() * 1e6 / decode_rounds as f64
    );

    let start = Instant::now();
    let mut converged = 0usize;
    for _ in 0..decode_rounds {
        if decode_i8(&clean_i8, 20).converged {
            converged += 1;
        }
    }
    let dec = start.elapsed();
    let single_i8_mbps = (decode_rounds * N) as f64 / dec.as_secs_f64() / 1e6;
    println!(
        "ldpc,decode_i8,codewords={decode_rounds},us_per_cw={:.2},mbps={single_i8_mbps:.2},converged={converged}",
        dec.as_secs_f64() * 1e6 / decode_rounds as f64
    );

    for batch in [8usize, 16] {
        let llrs: Vec<Vec<f32>> = (0..batch).map(|_| clean_llr.clone()).collect();
        let rounds = (decode_rounds / batch).max(1);
        let start = Instant::now();
        let mut total_converged = 0usize;
        for _ in 0..rounds {
            let results = decode_batch_f32(&llrs, 20);
            total_converged += results.iter().filter(|r| r.converged).count();
        }
        let dec = start.elapsed();
        let codewords = rounds * batch;
        let mbps = (codewords * N) as f64 / dec.as_secs_f64() / 1e6;
        println!(
            "ldpc,decode_f32_batch{batch},codewords={codewords},us_per_cw={:.2},mbps={mbps:.2},speedup={:.2},converged={total_converged}",
            dec.as_secs_f64() * 1e6 / codewords as f64,
            mbps / single_f32_mbps
        );
    }

    {
        let batch = 16usize;
        let llrs: Vec<Vec<i8>> = (0..batch).map(|_| clean_i8.clone()).collect();
        let rounds = (decode_rounds / batch).max(1);
        let start = Instant::now();
        let mut total_converged = 0usize;
        for _ in 0..rounds {
            let results = decode_batch_i8_fast(&llrs, 20);
            total_converged += results.iter().filter(|r| r.converged).count();
        }
        let dec = start.elapsed();
        let codewords = rounds * batch;
        let mbps = (codewords * N) as f64 / dec.as_secs_f64() / 1e6;
        println!(
            "ldpc,decode_i8_avx2_batch16,codewords={codewords},us_per_cw={:.2},mbps={mbps:.2},speedup={:.2},backend={},converged={total_converged}",
            dec.as_secs_f64() * 1e6 / codewords as f64,
            mbps / single_i8_mbps,
            wave_simd::backend()
        );
    }

    {
        let batch = 16usize;
        let garbage: Vec<Vec<i8>> = (0..batch)
            .map(|b| {
                (0..N)
                    .map(|v| if (v * 7 + b * 3) % 5 == 0 { 7i8 } else { -7 })
                    .collect()
            })
            .collect();
        let rounds = 100usize;
        let start = Instant::now();
        let mut used = 0usize;
        for _ in 0..rounds {
            let results = decode_batch_i8_fast(&garbage, 20);
            used = results[0].iterations;
        }
        let dec = start.elapsed();
        let codewords = rounds * batch;
        let mbps = (codewords * N) as f64 / dec.as_secs_f64() / 1e6;
        println!(
            "ldpc,decode_i8_avx2_batch16_forced20,codewords={codewords},us_per_cw={:.2},mbps={mbps:.2},iters={used}",
            dec.as_secs_f64() * 1e6 / codewords as f64
        );
    }

    {
        let batch = 16usize;
        let llrs: Vec<Vec<i8>> = (0..batch).map(|_| clean_i8.clone()).collect();
        let rounds = (decode_rounds / batch).max(1);
        let mut scratch = Avx2Scratch::new();
        let start = Instant::now();
        let mut total_converged = 0usize;
        for _ in 0..rounds {
            let outcome = scratch.decode_i8(&llrs, 20);
            total_converged += outcome.converged.iter().filter(|&&c| c).count();
        }
        let dec = start.elapsed();
        let codewords = rounds * batch;
        let mbps = (codewords * N) as f64 / dec.as_secs_f64() / 1e6;
        println!(
            "ldpc,decode_i8_avx2_batch16_scratch,codewords={codewords},us_per_cw={:.2},mbps={mbps:.2},speedup={:.2},converged={total_converged}",
            dec.as_secs_f64() * 1e6 / codewords as f64,
            mbps / single_i8_mbps
        );
    }

    {
        let batch = 16usize;
        let llrs: Vec<Vec<i8>> = (0..batch).map(|_| clean_i8.clone()).collect();
        let rounds = (decode_rounds / batch).max(1);
        let mut scratch = BatchScratch::new(batch);
        let start = Instant::now();
        let mut total_converged = 0usize;
        for _ in 0..rounds {
            let outcome = scratch.decode_i8(&llrs, 20);
            total_converged += outcome.converged.iter().filter(|&&c| c).count();
        }
        let dec = start.elapsed();
        let codewords = rounds * batch;
        let mbps = (codewords * N) as f64 / dec.as_secs_f64() / 1e6;
        println!(
            "ldpc,decode_i8_batch16_scratch,codewords={codewords},us_per_cw={:.2},mbps={mbps:.2},speedup={:.2},converged={total_converged}",
            dec.as_secs_f64() * 1e6 / codewords as f64,
            mbps / single_i8_mbps
        );
    }

    for batch in [8usize, 16, 32] {
        let llrs: Vec<Vec<i8>> = (0..batch).map(|_| clean_i8.clone()).collect();
        let rounds = (decode_rounds / batch).max(1);
        let start = Instant::now();
        let mut total_converged = 0usize;
        for _ in 0..rounds {
            let results = decode_batch_i8(&llrs, 20);
            total_converged += results.iter().filter(|r| r.converged).count();
        }
        let dec = start.elapsed();
        let codewords = rounds * batch;
        let mbps = (codewords * N) as f64 / dec.as_secs_f64() / 1e6;
        println!(
            "ldpc,decode_i8_batch{batch},codewords={codewords},us_per_cw={:.2},mbps={mbps:.2},speedup={:.2},converged={total_converged}",
            dec.as_secs_f64() * 1e6 / codewords as f64,
            mbps / single_i8_mbps
        );
    }

    println!("ldpc,snr_ebn0_db,ber,fer,codewords");
    for db in [2.0f32, 3.0, 4.0, 5.0] {
        let ebno = 10f32.powf(db / 10.0);
        let sigma = (1.0 / (2.0 * rate() * ebno)).sqrt();
        let rounds = 40usize;
        let mut bit_err = 0usize;
        let mut block_err = 0usize;
        for _ in 0..rounds {
            let mut info = vec![0u8; K];
            for bit in &mut info {
                *bit = (rng.next_u64() & 1) as u8;
            }
            let codeword = encode(&info);
            let llr: Vec<f32> = codeword
                .iter()
                .map(|&bit| {
                    let symbol = if bit == 0 { 1.0 } else { -1.0 };
                    let mut sample = Complex32::new(symbol, 0.0);
                    add_awgn(std::slice::from_mut(&mut sample), sigma, &mut rng);
                    2.0 * sample.re / (sigma * sigma)
                })
                .collect();
            let result = decode_f32(&llr, 30);
            let mut errors = 0usize;
            for i in 0..K {
                if result.bits[i] != info[i] {
                    errors += 1;
                }
            }
            bit_err += errors;
            if errors > 0 {
                block_err += 1;
            }
        }
        println!(
            "ldpc,{db:.1},{:.5},{:.4},{rounds}",
            bit_err as f64 / (rounds * K) as f64,
            block_err as f64 / rounds as f64
        );
    }
}

fn nr_e2e() {
    let base = LinkConfig {
        bg: BaseGraph::Bg1,
        tb_bits: 476,
        modulation: Modulation::Qpsk,
        fft: 64,
        cp: 16,
        pilot_spacing: 4,
        ofdm_symbols: 22,
        ncb: 0,
        rv: 0,
        iters: 20,
    };
    let bg2 = LinkConfig {
        bg: BaseGraph::Bg2,
        tb_bits: 276,
        ofdm_symbols: 16,
        ..base
    };
    let gain_norm = 1.0 / (1.0f32 + 0.25 + 0.04).sqrt();
    let two_taps = [
        Tap {
            delay: 0,
            gain: Complex32::new(gain_norm, 0.0),
        },
        Tap {
            delay: 3,
            gain: Complex32::new(0.5 * gain_norm, -0.2 * gain_norm),
        },
    ];
    run_nr_e2e_case(
        "awgn_bg1_a476_qpsk",
        base,
        &[],
        &[-2.0, 0.0, 2.0, 4.0],
        200,
        0x1111,
    );
    run_nr_e2e_case(
        "awgn_bg2_a276_qpsk",
        bg2,
        &[],
        &[-6.0, -4.0, -2.0, 0.0],
        200,
        0x2222,
    );
    run_nr_e2e_case(
        "pilot_bg1_a476_2tap",
        base,
        &two_taps,
        &[-4.0, -2.0, 0.0, 2.0],
        200,
        0x3333,
    );
}

fn run_nr_e2e_case(
    name: &str,
    cfg: LinkConfig,
    taps: &[Tap],
    esn0_db: &[f32],
    frames: usize,
    seed: u64,
) {
    let link = Link::new(cfg);
    let probe = link.transmit(&vec![0u8; cfg.tb_bits]);
    let audit = link.audit(&probe);
    println!(
        "nr_e2e_audit,{name},tb_crc={},seg_count={},seg_crc={},filler={},syndrome={},rate_len={},symbol_bits={},clean_llr={},all={}",
        audit.tb_crc_ok,
        audit.segment_count_ok,
        audit.segment_crc_ok,
        audit.filler_ok,
        audit.syndrome_ok,
        audit.rate_lengths_ok,
        audit.symbol_bits_ok,
        audit.clean_llr_ok,
        audit.all()
    );
    let coded_len: usize = link.e_per_block().iter().sum();
    let rate = cfg.tb_bits as f64 / coded_len as f64;
    let ebn0_offset_db = 10.0 * (rate * cfg.modulation.bits_per_symbol() as f64).log10();
    let mut rng = Rng::new(seed);
    println!("nr_e2e,{name},esn0_db,ebn0_db,sigma2,raw_ber,payload_ber,bler,noise_var,frames,decoded_frames");
    for &db in esn0_db {
        let sigma2 = 10f32.powf(-db / 10.0);
        let ebn0_db = f64::from(db) - ebn0_offset_db;
        let mut raw_errors = 0usize;
        let mut payload_errors = 0usize;
        let mut decoded_frames = 0usize;
        let mut bler = 0usize;
        let mut noise_sum = 0.0f64;
        for _ in 0..frames {
            let tb: Vec<u8> = (0..cfg.tb_bits)
                .map(|_| u8::from(rng.next_u64() & 1 == 1))
                .collect();
            let tx = link.transmit(&tb);
            let rx = link.propagate(&tx, taps, sigma2, &mut rng);
            let out = link.receive(&tx, &rx, Estimator::Pilot, sigma2);
            raw_errors += out.raw_errors;
            if let Some(errors) = out.payload_errors {
                payload_errors += errors;
                decoded_frames += 1;
            }
            bler += usize::from(out.bler);
            noise_sum += f64::from(out.noise_var);
        }
        let raw_ber = raw_errors as f64 / (frames * coded_len) as f64;
        let payload_ber = if decoded_frames == 0 {
            f64::NAN
        } else {
            payload_errors as f64 / (decoded_frames * cfg.tb_bits) as f64
        };
        println!(
            "nr_e2e,{name},{db:.1},{ebn0_db:.2},{sigma2:.6},{raw_ber:.5},{payload_ber:.5},{:.4},{:.5},{frames},{decoded_frames}",
            bler as f64 / frames as f64,
            noise_sum / frames as f64
        );
    }
}

fn nr_e2e_blocks() {
    let cfg = LinkConfig {
        bg: BaseGraph::Bg1,
        tb_bits: 9000,
        modulation: Modulation::Qpsk,
        fft: 64,
        cp: 16,
        pilot_spacing: 4,
        ofdm_symbols: 160,
        ncb: 0,
        rv: 0,
        iters: 24,
    };
    run_nr_e2e_blocks_case(
        "awgn_bg1_a9000_c2",
        cfg,
        &[],
        &[0.0, 1.0, 2.0, 2.25, 2.5, 2.75, 3.0, 4.0, 5.0, 6.0],
        200,
        0x4444,
    );
}

fn run_nr_e2e_blocks_case(
    name: &str,
    cfg: LinkConfig,
    taps: &[Tap],
    esn0_db: &[f32],
    frames: usize,
    seed: u64,
) {
    let link = Link::new(cfg);
    let c = link.segmenter().c();
    assert!(c > 1, "逐块模式要求多码块");
    let probe = link.transmit(&vec![0u8; cfg.tb_bits]);
    let audit = link.audit(&probe);
    println!(
        "nr_e2e_blocks_audit,{name},tb_crc={},seg_count={},seg_crc={},filler={},syndrome={},rate_len={},symbol_bits={},clean_llr={},all={},c={},kb={},z={},k_full={},n={},filler0={}",
        audit.tb_crc_ok,
        audit.segment_count_ok,
        audit.segment_crc_ok,
        audit.filler_ok,
        audit.syndrome_ok,
        audit.rate_lengths_ok,
        audit.symbol_bits_ok,
        audit.clean_llr_ok,
        audit.all(),
        link.segmenter().c(),
        link.segmenter().kb(),
        link.segmenter().z(),
        link.segmenter().k_full(),
        link.segmenter().n(),
        link.segmenter().filler(0)
    );
    let coded_len: usize = link.e_per_block().iter().sum();
    let rate = cfg.tb_bits as f64 / coded_len as f64;
    let ebn0_offset_db = 10.0 * (rate * cfg.modulation.bits_per_symbol() as f64).log10();
    let mut rng = Rng::new(seed);
    let mut header = String::from(
        "nr_e2e_blocks,name,esn0_db,ebn0_db,sigma2,raw_ber,frame_bler,decoded_frames,frames,noise_var",
    );
    for r in 0..c {
        header.push_str(&format!(
            ",b{r}_ok,b{r}_conv,b{r}_crc_fail,b{r}_payload_ber"
        ));
    }
    println!("{header}");
    for &db in esn0_db {
        let sigma2 = 10f32.powf(-db / 10.0);
        let ebn0_db = f64::from(db) - ebn0_offset_db;
        let mut raw_errors = 0usize;
        let mut decoded_frames = 0usize;
        let mut noise_sum = 0.0f64;
        let mut block_ok = vec![0usize; c];
        let mut block_conv = vec![0usize; c];
        let mut block_crc_fail = vec![0usize; c];
        let mut block_payload_errors = vec![0usize; c];
        let mut block_payload_bits = vec![0usize; c];
        for _ in 0..frames {
            let tb: Vec<u8> = (0..cfg.tb_bits)
                .map(|_| u8::from(rng.next_u64() & 1 == 1))
                .collect();
            let tx = link.transmit(&tb);
            let rx = link.propagate(&tx, taps, sigma2, &mut rng);
            let out = link.receive(&tx, &rx, Estimator::Pilot, sigma2);
            raw_errors += out.raw_errors;
            decoded_frames += usize::from(out.tb_crc_ok);
            noise_sum += f64::from(out.noise_var);
            assert_eq!(out.blocks.len(), c);
            for (r, block) in out.blocks.iter().enumerate() {
                block_ok[r] += usize::from(block.ok());
                block_conv[r] += usize::from(block.converged);
                block_crc_fail[r] += usize::from(block.crc24b_ok == Some(false));
                if let Some(errors) = block.payload_errors {
                    block_payload_errors[r] += errors;
                    block_payload_bits[r] += block.payload_bits;
                }
            }
        }
        let raw_ber = raw_errors as f64 / (frames * coded_len) as f64;
        let bler = 1.0 - decoded_frames as f64 / frames as f64;
        let mut line = format!(
            "nr_e2e_blocks,{name},{db:.2},{ebn0_db:.2},{sigma2:.6},{raw_ber:.5},{bler:.4},{decoded_frames},{frames},{:.5}",
            noise_sum / frames as f64
        );
        for r in 0..c {
            let payload_ber = if block_payload_bits[r] == 0 {
                f64::NAN
            } else {
                block_payload_errors[r] as f64 / block_payload_bits[r] as f64
            };
            line.push_str(&format!(
                ",{:.4},{:.4},{},{:.6}",
                block_ok[r] as f64 / frames as f64,
                block_conv[r] as f64 / frames as f64,
                block_crc_fail[r],
                payload_ber
            ));
        }
        println!("{line}");
    }
}

fn harq() {
    use wave_fec::{BaseGraph, HarqBuffer, TbSegmenter};

    let seg = TbSegmenter::new(BaseGraph::Bg1, 9000);
    assert_eq!(seg.c(), 2);
    let e = [6000usize, 6000];
    let frames = 200usize;
    let iters = 24usize;
    let full_ncb = seg.n() - 2 * seg.z();
    let lbrm = seg.lbrm_ncb(20_000, true);
    let limited = seg.lbrm_ncb(10_000, true);
    println!(
        "harq_audit,tb=9000,c={},n={},z={},full_ncb={},e0={},e1={},frames={frames},iters={iters},seed=0x48415251,rv_ir=0-1-2-3,rv_chase=0-0-0-0,tbs_lbrm=20000,n_ref={},lbrm_ncb={},limited_n_ref={},limited_ncb={}",
        seg.c(),
        seg.n(),
        seg.z(),
        full_ncb,
        e[0],
        e[1],
        lbrm.n_ref,
        lbrm.n_cb,
        limited.n_ref,
        limited.n_cb
    );
    let mut rng = Rng::new(0x4841_5251);
    println!("harq,seq,esn0_db,ebn0_db,round,frames,frame_bler,decoded,block0_ok,block1_ok,block0_ber,block1_ber");
    let rate = 9000.0 / (e[0] + e[1]) as f64;
    for seq in ["ir", "chase"] {
        for &db in &[0.0f32, 1.0, 2.0, 3.0, 4.0] {
            let sigma2 = 10f32.powf(-db / 10.0);
            let ebn0_db = f64::from(db) - 10.0 * rate.log10();
            let mut decoded = [0usize; 4];
            let mut block_ok = [[0usize; 2]; 4];
            let mut block_errors = [[0usize; 2]; 4];
            let mut block_bits = [[0usize; 2]; 4];
            for _ in 0..frames {
                let tb: Vec<u8> = (0..9000)
                    .map(|_| u8::from(rng.next_u64() & 1 == 1))
                    .collect();
                let infos = seg.segment(&tb);
                let matched: Vec<Vec<Vec<u8>>> = (0..4)
                    .map(|rv| seg.encode_rate_matched(&tb, &e, rv, 2, lbrm.n_cb))
                    .collect();
                let mut buffer = HarqBuffer::new(&seg);
                for round in 0..4usize {
                    let rv = if seq == "ir" { round } else { 0 };
                    let llr: Vec<Vec<f32>> = matched[rv]
                        .iter()
                        .map(|bits| bpsk_llr(bits, sigma2, &mut rng))
                        .collect();
                    assert_eq!(
                        buffer.push(&seg, &llr, &e, rv, 2, lbrm.n_cb),
                        Some(round + 1)
                    );
                    let blocks = buffer.decode_blocks(&seg, iters).expect("HARQ 软缓冲");
                    decoded[round] += usize::from(blocks.iter().all(wave_fec::BlockDecode::ok));
                    for (r, block) in blocks.iter().enumerate() {
                        block_ok[round][r] += usize::from(block.ok());
                        let len = seg.payload_len(r);
                        block_bits[round][r] += len;
                        if block.payload.len() >= len {
                            block_errors[round][r] += block.payload[..len]
                                .iter()
                                .zip(&infos[r][..len])
                                .filter(|(a, b)| a != b)
                                .count();
                        } else {
                            block_errors[round][r] += len;
                        }
                    }
                }
            }
            for round in 0..4usize {
                let bler = 1.0 - decoded[round] as f64 / frames as f64;
                let b0 = block_errors[round][0] as f64 / block_bits[round][0] as f64;
                let b1 = block_errors[round][1] as f64 / block_bits[round][1] as f64;
                println!(
                    "harq,{seq},{db:.1},{ebn0_db:.2},{},{frames},{bler:.4},{},{:.4},{:.4},{b0:.6},{b1:.6}",
                    round + 1,
                    decoded[round],
                    block_ok[round][0] as f64 / frames as f64,
                    block_ok[round][1] as f64 / frames as f64
                );
            }
        }
    }
}

fn bpsk_llr(bits: &[u8], sigma2: f32, rng: &mut Rng) -> Vec<f32> {
    let sigma = sigma2.sqrt();
    bits.iter()
        .map(|&bit| {
            let x = (if bit == 0 { 1.0 } else { -1.0 }) + sigma * rng.gaussian_f32();
            (2.0 * x / sigma2).clamp(-1.0e6, 1.0e6)
        })
        .collect()
}

fn ftn() {
    println!("ftn,tau,ebn0_db,ber,se_bits_per_t,isi_tap1,samples");
    let mut rng = Rng::new(0xF7);
    for tau in [1.0f32, 0.8, 0.7] {
        let cfg = FtnConfig {
            tau,
            ..FtnConfig::default()
        };
        let taps = wave_ftn::autocorrelation(&cfg, 3);
        let isi = taps[1].abs() / taps[0];
        for db in [4.0f32, 6.0, 8.0, 10.0] {
            let ebno = 10f32.powf(db / 10.0);
            // QPSK: Es = 1, 2 bit/symbol; Eb/N0 = Es/(2σ²) / 2 = 1/(4σ²)
            let sigma = (4.0 / ebno).sqrt();
            let trials = 10usize;
            let count = 512usize;
            let mut errors = 0usize;
            let mut total = 0usize;
            for _ in 0..trials {
                let tx: Vec<Complex32> = (0..count)
                    .map(|_| {
                        Complex32::new(
                            if rng.next_u64() & 1 == 0 { AMP } else { -AMP },
                            if rng.next_u64() & 1 == 0 { AMP } else { -AMP },
                        )
                    })
                    .collect();
                let mut waveform = modulate(&tx, &cfg);
                add_awgn(&mut waveform, sigma, &mut rng);
                let correlated = correlate(&waveform, &cfg, 10);
                let rx = cancel_isi(&correlated.symbols, &correlated.taps);
                let n = tx.len().min(rx.len());
                errors += bit_errors(&tx[..n], &rx[..n]);
                total += n * 2;
            }
            println!(
                "ftn,{tau:.1},{db:.1},{:.5},{:.3},{isi:.4},{total}",
                errors as f64 / total as f64,
                (2.0 / tau) as f64
            );
        }
    }
}
