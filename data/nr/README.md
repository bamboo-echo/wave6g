# 38.212 基图源数据

- `5G_bg1.csv` / `5G_bg2.csv`：3GPP TS 38.212 表 5.3.2-1 的移位系数，
  转录自 NVlabs/sionna v2.0.1
  `src/sionna/phy/fec/ldpc/codes/5G_bg1.csv`、`5G_bg2.csv`。
- `sionna_encoding.py`、`ldpc_encode.m`：对照用的第三方编码流程，未参与构建。
- 生成 Rust 表：`python tools/gen_nr_tables.py`。

CSV 格式：两行表头，随后 `row;col;shift_i_ls0..7`，空 `row` 沿用上一行。
