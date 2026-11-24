"""生成 38.212 5.3.1.2 的 1024 长可靠性序列（Rust 静态表）。"""

from pathlib import Path

from py3gpp.helper import frozen_pos_table

OUT = Path(__file__).resolve().parents[1] / "crates" / "wave-fec" / "src" / "polar_tables.rs"


def main() -> None:
    q = [int(v) for v in frozen_pos_table]
    assert len(q) == 1024
    assert sorted(q) == list(range(1024)), "序列不是 0..1023 的置换"
    lines = [
        "//! 38.212 表 5.3.1.2-1：1024 长 Polar 可靠性序列（由 py3gpp 转录）。",
        "//! `POLAR_SEQ[i]` 是第 `i` 个可靠位置对应的信道索引；越靠后越可靠。",
        "",
        "/// 38.212 Polar 可靠性序列。",
        "pub const POLAR_SEQ: [u16; 1024] = [",
    ]
    for i in range(0, 1024, 16):
        chunk = ", ".join(str(v) for v in q[i : i + 16])
        lines.append(f"    {chunk},")
    lines.append("];")
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    print(f"wrote {OUT} ({OUT.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
