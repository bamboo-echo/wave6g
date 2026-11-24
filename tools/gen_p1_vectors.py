"""P1 vectors: small-Kb BG2, segmentation/CRC24B, filler-aware rate matching.

py3gpp 0.6.0 cannot encode BG2 with Kb<10: nrLDPCEncode always derives
Zc = K/10 and then multiplies a 4xKbZ submatrix by a length-K vector, so
K=108/320/648 raises a matmul dimension error.  For those cases this script
builds the lifted BG2 matrix from Sionna's bg2.csv and solves H*c=0 with a
generic GF(2) elimination.  That is a separate encoder, but it is not the
py3gpp encoder; the file records that explicitly.

Segmentation and filler-aware rate matching use py3gpp directly (Kb=10).
"""

from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np
import py3gpp
from py3gpp.nrDLSCHInfo import getZarray

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "nr" / "vectors"
OFDM_OUT = ROOT / "data" / "ofdm" / "vectors"
BG2_CSV = Path(py3gpp.__file__).resolve().parent / "codes" / "bg2.csv"


def info_bits(k: int) -> np.ndarray:
    return np.array([1 if ((i * 7 + 3) % 5) < 2 else 0 for i in range(k)], dtype=np.uint8)


def load_bg2(i_ls: int) -> np.ndarray:
    bm = np.zeros((42, 52), dtype=int) - 1
    table = np.genfromtxt(BG2_CSV, delimiter=";")
    row = 0
    for r in range(2, table.shape[0]):
        if not np.isnan(table[r, 0]):
            row = int(table[r, 0])
        col = int(table[r, 1])
        bm[row, col] = int(table[r, i_ls + 2])
    return bm


def lifted_h(bm: np.ndarray, kb: int, z: int) -> np.ndarray:
    cols = list(range(kb)) + list(range(10, 52))
    h = np.zeros((42 * z, len(cols) * z), dtype=np.uint8)
    for br in range(42):
        for ci, bc in enumerate(cols):
            shift = int(bm[br, bc])
            if shift < 0:
                continue
            for i in range(z):
                h[br * z + i, ci * z + (i + shift) % z] = 1
    return h


def solve_parity(h: np.ndarray, info: np.ndarray) -> np.ndarray:
    k = info.size
    p = h.shape[1] - k
    syndrome = (h[:, :k].astype(np.int32) @ info.astype(np.int32)) % 2
    aug = np.concatenate([h[:, k:], syndrome[:, None].astype(np.uint8)], axis=1)
    for col in range(p):
        candidates = np.flatnonzero(aug[col:, col])
        if candidates.size == 0:
            raise SystemExit(f"parity matrix singular at column {col}")
        pivot = col + int(candidates[0])
        if pivot != col:
            aug[[col, pivot]] = aug[[pivot, col]]
        rows = np.flatnonzero(aug[col + 1 :, col]) + col + 1
        if rows.size:
            aug[rows] ^= aug[col]
    parity = np.zeros(p, dtype=np.uint8)
    for i in range(p - 1, -1, -1):
        tail = int(
            np.dot(aug[i, i + 1 : p].astype(np.int32), parity[i + 1 :].astype(np.int32))
        ) % 2
        parity[i] = aug[i, p] ^ tail
    cw = np.concatenate([info, parity])
    if np.any((h.astype(np.int32) @ cw.astype(np.int32)) % 2):
        raise SystemExit("generic encoder produced a non-codeword")
    return cw


def gen_small_kb() -> None:
    cases = [(6, 18), (8, 40), (9, 72)]
    with (OUT / "bg2_kb_small.txt").open("w", encoding="ascii", newline="\n") as f:
        f.write("# reference: Sionna bg2.csv + generic GF(2) elimination\n")
        f.write("# py3gpp nrLDPCEncode rejects these Kb<10 cases (matmul dimension error)\n")
        for kb, z in cases:
            i_ls = next(i for i, row in enumerate(getZarray()) if z in row)
            bm = load_bg2(i_ls)
            h = lifted_h(bm, kb, z)
            k = kb * z
            info = info_bits(k)
            cw = solve_parity(h, info)
            assert cw.size == (42 + kb) * z
            f.write(f"case bg=2 z={z} kb={kb} K={k} N={cw.size}\n")
            f.write("info=" + "".join(str(int(b)) for b in info) + "\n")
            f.write("cw=" + "".join(str(int(b)) for b in cw) + "\n")
            print(f"bg2 kb={kb} z={z}: K={k} N={cw.size} ones={int(cw.sum())}")


def marker_block(block: np.ndarray) -> str:
    return "".join("2" if int(b) == -1 else str(int(b)) for b in block)


def gen_segmentation() -> None:
    cases = [(1, 500), (1, 9000), (2, 1200), (2, 9001)]
    with (OUT / "segment_vectors.txt").open("w", encoding="ascii", newline="\n") as f:
        f.write("# reference: py3gpp.nrCodeBlockSegmentLDPC; 2 means filler (-1)\n")
        for bg, b in cases:
            tb = info_bits(b)
            blocks = py3gpp.nrCodeBlockSegmentLDPC(tb, bg)
            if blocks.ndim == 1:
                blocks = blocks[:, None]
            c = blocks.shape[1]
            k = blocks.shape[0]
            fillers = [int(np.count_nonzero(blocks[:, r] == -1)) for r in range(c)]
            f.write(f"case bg={bg} b={b} c={c} K={k} F={fillers[0]}\n")
            f.write("tb=" + "".join(str(int(x)) for x in tb) + "\n")
            for r in range(c):
                f.write(f"block{r}=" + marker_block(blocks[:, r]) + "\n")
            print(f"segment bg={bg} b={b}: C={c} K={k} F={fillers}")


def gen_filler_rate_match() -> None:
    cases = [
        (1, 500, 2000, 0, 2, "QPSK"),
        (1, 9000, 12000, 0, 2, "QPSK"),
        (2, 1000, 2080, 1, 4, "16QAM"),
    ]
    with (OUT / "rate_match_filler.txt").open("w", encoding="ascii", newline="\n") as f:
        f.write("# reference: py3gpp segmentation -> nrLDPCEncode -> nrRateMatchLDPC\n")
        f.write("# py3gpp has no explicit Ncb; Ncb=N-2Z is implicit here\n")
        for bg, b, e_len, rv, qm, mod in cases:
            tb = info_bits(b)
            cbs = py3gpp.nrCodeBlockSegmentLDPC(tb, bg)
            if cbs.ndim == 1:
                cbs = cbs[:, None]
            enc = py3gpp.nrLDPCEncode(cbs, bg)
            out = py3gpp.nrRateMatchLDPC(enc, e_len, rv, mod, 1)
            c = enc.shape[1]
            f.write(
                f"case bg={bg} b={b} c={c} E={e_len} rv={rv} qm={qm} K={cbs.shape[0]} "
                f"F={int(np.count_nonzero(cbs[:, 0] == -1))}\n"
            )
            f.write("tb=" + "".join(str(int(x)) for x in tb) + "\n")
            f.write("e=" + "".join(str(int(x)) for x in out) + "\n")
            print(f"rate_match bg={bg} b={b}: C={c} E={e_len} rv={rv} qm={qm}")


def gen_ncb_rate_match() -> None:
    """Explicit Ncb < N vectors using an independent circular-buffer model.

    py3gpp.nrRateMatchLDPC has no Ncb argument (it always uses Ncb=N), so this
    cannot be a py3gpp rate-match vector.  The codeword comes from py3gpp; the
    selection, filler skip, repetition and Qm interleaving are reimplemented
    here from 38.212 5.4.2.1/5.4.2.2 with Ncb explicitly.
    """
    cases = [
        (1, 500, 1000, 1200, 1, 2, "QPSK"),
        (1, 500, 1200, 1600, 2, 4, "16QAM"),
        (2, 1000, 3000, 3200, 3, 2, "QPSK"),
    ]
    coeff = {1: [0, 17, 33, 56], 2: [0, 13, 25, 43]}
    with (OUT / "rate_match_ncb.txt").open("w", encoding="ascii", newline="\n") as f:
        f.write("# independent Ncb selection; py3gpp nrRateMatchLDPC has no Ncb parameter\n")
        for bg, b, ncb, e_len, rv, qm, mod in cases:
            tb = info_bits(b)
            cbs = py3gpp.nrCodeBlockSegmentLDPC(tb, bg)
            if cbs.ndim == 1:
                cbs = cbs[:, None]
            enc = py3gpp.nrLDPCEncode(cbs, bg)
            n = enc.shape[0]
            z = n // (66 if bg == 1 else 50)
            k0 = (coeff[bg][rv] * ncb // n) * z
            buf = enc[:ncb, 0]
            seq = np.concatenate([buf[k0:], buf[:k0]])
            selected = seq[seq != -1]
            repeats = int(np.ceil(e_len / selected.size))
            selected = np.tile(selected, repeats)[:e_len]
            out = selected.reshape(qm, e_len // qm).ravel(order="F")
            f.write(
                f"case bg={bg} b={b} N={n} Z={z} Ncb={ncb} E={e_len} rv={rv} qm={qm} "
                f"K={cbs.shape[0]} F={int(np.count_nonzero(cbs[:, 0] == -1))}\n"
            )
            f.write("tb=" + "".join(str(int(x)) for x in tb) + "\n")
            f.write("e=" + "".join(str(int(x)) for x in out) + "\n")
            print(f"ncb RM bg={bg} b={b}: Ncb={ncb} rv={rv} qm={qm} k0={k0}")


def gen_ofdm_pilot() -> None:
    """Independent NumPy reference for the comb-pilot estimator.

    py3gpp has no generic comb-pilot API (nrChannelEstimate is DMRS-shaped),
    so this is not a py3gpp vector.  It independently evaluates the CFR of a
    static tapped-delay channel, builds the noiseless frequency grid, and
    stores the data-bin channel estimate.
    """
    cases = [
        [(0, 1.0 + 0.0j), (3, 0.5 - 0.2j)],
        [(0, 1.0 + 0.0j), (10, 0.3 + 0.4j)],
    ]
    n, cp, spacing, symbols = 64, 16, 4, 4
    pilot_bins = list(range(1, n, spacing))
    data_bins = [b for b in range(2, n) if b not in pilot_bins]
    payload_bits = info_bits(len(data_bins) * 2)
    payload = [
        complex(1.0 if payload_bits[2 * i] == 0 else -1.0,
                1.0 if payload_bits[2 * i + 1] == 0 else -1.0) / np.sqrt(2.0)
        for i in range(len(data_bins))
    ]
    with (OFDM_OUT / "pilot_estimate.txt").open(
        "w", encoding="ascii", newline="\n"
    ) as f:
        f.write("# independent NumPy CFR/DFT reference; py3gpp has no comb-pilot API\n")
        for taps in cases:
            cfr = np.array(
                [
                    sum(g * np.exp(-2j * np.pi * b * d / n) for d, g in taps)
                    for b in range(n)
                ]
            )
            grid = np.zeros(n - 1, dtype=complex)
            for b in range(1, n):
                grid[b - 1] = cfr[b] if b in pilot_bins else payload[data_bins.index(b)]
            expected = np.array([cfr[b] for b in data_bins])
            f.write(
                f"case n={n} cp={cp} spacing={spacing} symbols={symbols} taps={len(taps)}\n"
            )
            for d, g in taps:
                f.write(f"tap={d},{g.real:.9g},{g.imag:.9g}\n")
            f.write("grid=" + ";".join(f"{v.real:.9g},{v.imag:.9g}" for v in grid) + "\n")
            f.write(
                "h=" + ";".join(f"{v.real:.9g},{v.imag:.9g}" for v in expected) + "\n"
            )
            print(f"ofdm pilot taps={len(taps)} delay_max={max(d for d, _ in taps)}")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    OFDM_OUT.mkdir(parents=True, exist_ok=True)
    gen_small_kb()
    gen_segmentation()
    gen_filler_rate_match()
    gen_ncb_rate_match()
    gen_ofdm_pilot()


if __name__ == "__main__":
    main()
