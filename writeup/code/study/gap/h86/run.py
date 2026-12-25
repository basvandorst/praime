import numpy as np, subprocess, json, math, sys
rng = np.random.default_rng(86)
def f2(N):
    V2 = int(100 * math.sqrt(N))
    out = subprocess.run(["./facets_int", str(N), str(V2)], capture_output=True, text=True).stdout
    return int(out.split("f2=")[1].split()[0])
def ratio(N): return f2(N) / (4 * math.pi * N ** 0.75)
def r3zero(N):
    while N % 4 == 0: N //= 4
    return N % 8 == 7
res = {}
# clause 2
N2 = sorted(rng.integers(10**6, 11 * 10**5, 40).tolist()); R2 = [ratio(N) for N in N2]
res["c2"] = dict(N=N2, ratio=R2, mean=float(np.mean(R2)), sd=float(np.std(R2, ddof=1)), se=float(np.std(R2, ddof=1) / math.sqrt(40)))
# clause 3
N3 = sorted(rng.integers(10**7, 11 * 10**6, 40).tolist()); R3 = [ratio(N) for N in N3]
res["c3"] = dict(N=N3, ratio=R3, mean=float(np.mean(R3)), sd=float(np.std(R3, ddof=1)), se=float(np.std(R3, ddof=1) / math.sqrt(40)))
# clause 4: 20 N with r_3 = 0 and 20 with r_3 > 0
z, nz = [], []
while len(z) < 20 or len(nz) < 20:
    N = int(rng.integers(10**6, 11 * 10**5))
    if r3zero(N):
        if len(z) < 20: z.append(N)
    elif len(nz) < 20: nz.append(N)
Rz = [ratio(N) for N in z]; Rnz = [ratio(N) for N in nz]
res["c4"] = dict(Nzero=z, ratio_zero=Rz, mean_zero=float(np.mean(Rz)), se_zero=float(np.std(Rz, ddof=1) / math.sqrt(20)),
                 Npos=nz, ratio_pos=Rnz, mean_pos=float(np.mean(Rnz)), se_pos=float(np.std(Rnz, ddof=1) / math.sqrt(20)),
                 rel_diff_percent=float(100 * (np.mean(Rz) - np.mean(Rnz)) / np.mean(Rnz)))
# clause 5: perfect squares
rs = list(range(1000, 1050, 5)); N5 = [r * r for r in rs]; R5 = [ratio(N) for N in N5]
res["c5"] = dict(r=rs, ratio=R5, mean=float(np.mean(R5)), se=float(np.std(R5, ddof=1) / math.sqrt(10)),
                 rel_diff_percent=float(100 * (np.mean(R5) - res["c2"]["mean"]) / res["c2"]["mean"]))
json.dump(res, open("results.json", "w"), indent=1)
for k in ["c2", "c3"]: print(k, "mean %.5f sd %.5f se %.5f" % (res[k]["mean"], res[k]["sd"], res[k]["se"]))
print("c4 zero %.5f +- %.5f  pos %.5f +- %.5f  diff %.2f %%" % (res["c4"]["mean_zero"], res["c4"]["se_zero"], res["c4"]["mean_pos"], res["c4"]["se_pos"], res["c4"]["rel_diff_percent"]))
print("c5 squares mean %.5f +- %.5f  diff vs c2 %.2f %%" % (res["c5"]["mean"], res["c5"]["se"], res["c5"]["rel_diff_percent"]))
print("c5 individual", ["%.4f" % x for x in R5])
