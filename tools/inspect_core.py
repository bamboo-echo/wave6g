import csv

for bg, kb in (("bg1", 22), ("bg2", 10)):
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
            rows.setdefault(cur, []).append((int(p[1]), [int(x) for x in p[2:10]]))
    print(bg)
    for r in range(4):
        print(" row", r, [(c, s) for c, s in rows[r] if kb <= c < kb + 4])
