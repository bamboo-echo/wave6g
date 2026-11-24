with open("D:/KF/wave6g/data/nr/5G_bg1.csv", newline="") as f:
    for i, line in enumerate(f):
        if i < 10:
            print(i, repr(line))
        else:
            break
