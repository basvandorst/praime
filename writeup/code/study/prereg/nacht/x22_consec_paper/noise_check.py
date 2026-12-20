import math, sys
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x22_consec_paper")
from check_x22 import read_counts, delta, units
for fn in ("known_0_1e10.txt", "known_0_1e9_b1e8.txt"):
    B = read_counts(f"/home/bas/tien-experimenten/nacht/x20_consecutive/data/{fn}")
    print(fn)
    for q in (3, 4, 5, 8):
        dd, sig = [], []
        for i in range(1, len(B)):
            t = {k: B[i]["P"][q][k] - B[i - 1]["P"][q].get(k, 0) for k in B[i]["P"][q]}
            d, n = delta(t, q)
            diag = [k for k in d if k[0] == k[1]]
            dd.append(sum(d[k] for k in diag) / len(diag))
            sig.append(len(units(q)) / math.sqrt(n) / math.sqrt(len(diag)))
        sd = [dd[i - 1] - 2 * dd[i] + dd[i + 1] for i in range(1, len(dd) - 1)]
        obs = math.sqrt(sum(x * x for x in sd) / len(sd))
        exp = math.sqrt(sum(sig[i - 1] ** 2 + 4 * sig[i] ** 2 + sig[i + 1] ** 2 for i in range(1, len(dd) - 1)) / len(sd))
        print(f"  q={q} blocks={len(dd)} rms second difference of mean-diag delta = {obs:.2e}, multinomial expectation = {exp:.2e}, ratio {obs/exp:.2f}")
