"""Long sequences for a few classes: J(r) by the factoring route, r <= RMAX; exact BM fit; saves results3_<tag>.json."""
import sys, json, time, math
from lib_fact import J_window
from lib11 import berlekamp_massey, eigenvalues_from_connection
tag = sys.argv[1]; RMAX = int(sys.argv[2]); jobs = sys.argv[3:]   # each job: n,k,L,Gbits
out = []; t0 = time.time()
for job in jobs:
    n, k, L, Gs = job.split(",")
    n, k, L = int(n), int(k), int(L); G = [int(c) for c in Gs]
    seq = [J_window(G, L, k, r) for r in range(1, RMAX + 1)]
    E = [seq[i] - 2 ** ((i + 1) * k) for i in range(len(seq))]
    C, B = berlekamp_massey(E)
    ev = eigenvalues_from_connection(C)
    w = {}
    for z in ev:
        a = abs(z); key = round(2 * math.log2(a), 2) if a > 1e-9 else None
        w[key] = w.get(key, 0) + 1
    out.append({"n": n, "k": k, "L": L, "G": Gs, "J": seq, "E": E, "B": B, "stable": len(E) >= 2 * B + 2, "weights": w,
                "eig": [str(complex(round(z.real, 4), round(z.imag, 4))) for z in ev]})
    print(f"n={n} k={k} L={L} G={Gs} r<={RMAX} B={B} stable={len(E) >= 2*B+2} weights={w} {time.time()-t0:.0f}s", flush=True)
json.dump(out, open(f"results3_{tag}.json", "w"), indent=1)
