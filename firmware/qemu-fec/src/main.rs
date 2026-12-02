//! QEMU `netduinoplus2`（Cortex-M4F）裸机：QC-LDPC 整数编码 + 校验。
//!
//! ```text
//! qemu-system-arm -M netduinoplus2 -semihosting -kernel target/thumbv7em-none-eabihf/release/qemu-fec
//! ```

#![no_std]
#![no_main]

use cortex_m_rt::entry;
use cortex_m_semihosting::{debug, hprintln};
use panic_halt as _;
use wave_fec::qc_enc::{K, N};
use wave_fec::{encode_qc_into, syndrome_ok_qc};

static mut INFO: [u8; K] = [0; K];
static mut CODEWORD: [u8; N] = [0; N];

#[entry]
fn main() -> ! {
    // SAFETY: 裸机单核，启动后没有其他执行上下文访问这些 static。
    let info = unsafe { &mut *(&raw mut INFO) };
    let codeword = unsafe { &mut *(&raw mut CODEWORD) };

    let mut state = 0x1234_5678u32;
    for bit in info.iter_mut() {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        *bit = ((state >> 16) & 1) as u8;
    }

    encode_qc_into(info, codeword);
    let ok = syndrome_ok_qc(codeword);

    // 翻转 1 位，校验器必须报错。
    codeword[17] ^= 1;
    let detects = !syndrome_ok_qc(codeword);
    codeword[17] ^= 1;

    hprintln!(
        "qemu-fec: k={} n={} syndrome={} single_bit_detected={}",
        K, N, ok, detects
    );

    if ok && detects {
        hprintln!("qemu-fec: PASS");
        debug::exit(debug::EXIT_SUCCESS);
    } else {
        hprintln!("qemu-fec: FAIL");
        debug::exit(debug::EXIT_FAILURE);
    }

    loop {}
}
