import sys
z = {}
for line in open("v9.txt"):
    f = line.split()
    z[int(f[0])] = [float(x) for x in f[3:]]
worst = 0.0
wd = None
cnt = 0
for n in range(14, 28):
    for line in open(f"../h_kr/vsmall_{n}.txt"):
        f = line.split()
        d, V = int(f[0]), float(f[5])
        p = z[d][n - 14]
        scale = max(abs(V), abs(p), 1.0)
        r = abs(p - V) / scale
        cnt += 1
        if r > worst:
            worst, wd = r, (n, d, V, p)
print("compared", cnt, "worst rel diff", worst, wd)
