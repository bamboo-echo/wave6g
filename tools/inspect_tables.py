import csv

for bg in ("bg1", "bg2"):
    rows = {}
    with open(f"D:/KF/wave6g/data/nr/5G_{bg}.csv", newline="") as f:
        rd = csv.reader(f, delimiter=";")
        next(rd); next(rd)
        cur = None
        for p in rd:
            if not p or len(p) < 10:
                continue
            if p[0].strip():
                cur = int(p[0])
            col = int(p[1])
            rows.setdefault(cur, []).append((col, [int(x) for x in p[2:10]]))
    kb = 22 if bg == "bg1" else 10
    print(bg, "rows", len(rows), "min", min(rows), "max", max(rows))
    for r in sorted(rows)[:10]:
        print(" row", r, [(c, s[0]) for c, s in rows[r] if c >= kb - 2])
