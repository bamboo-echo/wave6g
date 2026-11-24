"""从 38.212 BG CSV 生成 Rust 静态表。

CSV 来源：NVlabs/sionna v2.0.1
  src/sionna/phy/fec/ldpc/codes/5G_bg1.csv
  src/sionna/phy/fec/ldpc/codes/5G_bg2.csv
表本身是 3GPP TS 38.212 的基图移位系数。
"""

import csv
from pathlib import Path

ROOT = Path("D:/KF/wave6g")
OUT = ROOT / "crates/wave-fec/src/nr_tables.rs"


def load(bg):
    rows = {}
    with open(ROOT / f"data/nr/5G_{bg}.csv", newline="") as f:
        rd = csv.reader(f, delimiter=";")
        next(rd)
        next(rd)
        cur = None
        for p in rd:
            if not p or len(p) < 10:
                continue
            if p[0].strip():
                cur = int(p[0])
            if cur is None:
                raise SystemExit(f"{bg}: 数据行出现在行号之前")
            rows.setdefault(cur, []).append(
                (int(p[1]), [int(x) for x in p[2:10]])
            )
    flat = [(r, c, s) for r, entries in rows.items() for c, s in entries]
    flat.sort(key=lambda e: (e[0], e[1]))
    return flat


def emit(name, entries):
    lines = [f"pub static {name}: &[NrEntry] = &["]
    for r, c, s in entries:
        shifts = ", ".join(str(x) for x in s)
        lines.append(
            f"    NrEntry {{ row: {r}, col: {c}, shifts: [{shifts}] }},"
        )
    lines.append("];")
    return "\n".join(lines)


def main():
    bg1 = load("bg1")
    bg2 = load("bg2")
    text = f"""// 由 tools/gen_nr_tables.py 生成，勿手改。
//
// 数据来源：3GPP TS 38.212 基图移位系数，经 NVlabs/sionna v2.0.1
// `src/sionna/phy/fec/ldpc/codes/5G_bg1.csv` / `5G_bg2.csv` 转录。
// 每个条目给出一组 (row, col) 在 8 个 lifting 集下的移位值。

/// 一个基图非零块：行、列、8 个 lifting 集对应的循环移位。
pub struct NrEntry {{
    /// 基图行号。
    pub row: u8,
    /// 基图列号。
    pub col: u8,
    /// lifting 集 0..7 的移位值。
    pub shifts: [i16; 8],
}}

/// BG1：46 行 × 68 列，{len(bg1)} 个非零块。
{emit("BG1_ENTRIES", bg1)}

/// BG2：42 行 × 52 列，{len(bg2)} 个非零块。
{emit("BG2_ENTRIES", bg2)}
"""
    OUT.write_text(text, encoding="utf-8")
    print(f"wrote {OUT} ({OUT.stat().st_size} bytes), bg1={len(bg1)} bg2={len(bg2)}")


if __name__ == "__main__":
    main()
