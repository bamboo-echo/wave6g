"""Generate fixed 38.212 codeword vectors with py3gpp for bit-exact Rust tests.

py3gpp implements two independent encoders (Sionna and Thangaraj); we require
both to agree before writing a vector.
"""

from pathlib import Path

import numpy as np
import py3gpp

OUT = Path(__file__).resolve().parents[1] / "data" / "nr" / "vectors"


def info_bits(k: int) -> np.ndarray:
    return np.array([1 if ((i * 7 + 3) % 5) < 2 else 0 for i in range(k)], dtype=np.uint8)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    cases = [(1, 384), (1, 208), (2, 384), (2, 120)]
    for bg, z in cases:
        kb = 22 if bg == 1 else 10
        k = kb * z
        cbs = info_bits(k).reshape(k, 1)
        punctured = py3gpp.nrLDPCEncode(cbs.copy(), bg, algo="sionna")[:, 0]
        other = py3gpp.nrLDPCEncode(cbs.copy(), bg, algo="thangaraj")[:, 0]
        if not np.array_equal(punctured, other):
            raise SystemExit(f"py3gpp 两条路径不一致 bg={bg} z={z}")
        # nrLDPCEncode punctures the first 2Z systematic bits; restore them.
        full = np.concatenate([cbs[: 2 * z, 0], punctured])
        assert full.size == (68 if bg == 1 else 52) * z
        name = f"bg{bg}_z{z}.txt"
        with (OUT / name).open("w", encoding="ascii", newline="\n") as f:
            f.write(f"bg={bg}\nz={z}\n")
            f.write("info=" + "".join(str(int(b)) for b in cbs[:, 0]) + "\n")
            f.write("cw=" + "".join(str(int(b)) for b in full) + "\n")
        print(f"{name}: K={k} N={full.size} bits={int(full.sum())}")

    rm_cases = [
        (1, 384, 0, 2, 8000, "QPSK"),
        (1, 384, 1, 4, 12000, "16QAM"),
        (1, 384, 2, 2, 5000, "QPSK"),
        (1, 384, 3, 6, 9000, "64QAM"),
        (2, 384, 0, 2, 4000, "QPSK"),
        (2, 384, 1, 4, 8000, "16QAM"),
        (2, 384, 2, 6, 6000, "64QAM"),
        (2, 384, 3, 2, 3000, "QPSK"),
    ]
    with (OUT / "rate_match.txt").open("w", encoding="ascii", newline="\n") as f:
        for bg, z, rv, qm, e_len, mod in rm_cases:
            kb = 22 if bg == 1 else 10
            k = kb * z
            cbs = info_bits(k).reshape(k, 1)
            punctured = py3gpp.nrLDPCEncode(cbs.copy(), bg, algo="sionna")[:, 0]
            out = py3gpp.nrRateMatchLDPC(
                punctured.reshape(-1, 1), e_len, rv, mod, 1
            )
            assert out.size == e_len
            f.write(f"case bg={bg} z={z} rv={rv} qm={qm} E={e_len}\n")
            f.write("e=" + "".join(str(int(b)) for b in out) + "\n")
    print(f"rate_match.txt: {len(rm_cases)} cases")

    polar_cases = [(100, 512), (64, 128), (256, 1024), (32, 64)]
    with (OUT / "polar.txt").open("w", encoding="ascii", newline="\n") as f:
        for k, n in polar_cases:
            payload = info_bits(k)
            cw = py3gpp.nrPolarEncode(payload, n, nmax=int(np.log2(n)))
            assert cw.size == n
            f.write(f"case k={k} n={n}\n")
            f.write("payload=" + "".join(str(int(b)) for b in payload) + "\n")
            f.write("cw=" + "".join(str(int(b)) for b in cw) + "\n")
    print(f"polar.txt: {len(polar_cases)} cases")

    polar_rm_cases = [(100, 512, 800), (100, 512, 1024), (64, 128, 256)]
    with (OUT / "polar_rate_match.txt").open("w", encoding="ascii", newline="\n") as f:
        for k, n, e_len in polar_rm_cases:
            payload = info_bits(k)
            cw = py3gpp.nrPolarEncode(payload, n, nmax=int(np.log2(n)))
            out = py3gpp.nrRateMatchPolar(cw, k, e_len, False)
            assert out.size == e_len
            f.write(f"case k={k} n={n} E={e_len}\n")
            f.write("payload=" + "".join(str(int(b)) for b in payload) + "\n")
            f.write("e=" + "".join(str(int(b)) for b in out) + "\n")
    print(f"polar_rate_match.txt: {len(polar_rm_cases)} cases")


if __name__ == "__main__":
    main()
