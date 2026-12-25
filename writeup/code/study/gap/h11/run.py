"""J(r) over F_{2^r} for small (n, k, L) and several G; fit the error sequence; report eigenvalue count and weights."""
import sys, json, time, itertools, math
import numpy as np
from lib11 import J_sequence, berlekamp_massey, eigenvalues_from_connection

q = 2
out = {}
rows = []
cases = []
for n in (4, 5, 6, 7, 8):
    for k in range(1, n // 2):
        for L in range(k + 1, n // 2 + 1):
            if L < n - k:  # core condition k < L < n - k
                cases.append((n, k, L))
RMAX = {1: 12, 2: 11, 3: 7, 4: 5}
t0 = time.time()
for (n, k, L) in cases:
    # G: all monic degree-n polynomials over F_2 with zero low part (c_i = 0 for i < k): the class representatives
    reps = []
    for bits in itertools.product((0, 1), repeat=n - k):
        G = [0] * k + list(bits) + [1]
        reps.append(G)
    results = []
    for G in reps:
        seq = J_sequence(G, L, k, RMAX.get(L, 5))
        E = [seq[i] - q ** ((i + 1) * k) for i in range(len(seq))]
        C, B = berlekamp_massey(E)
        ev = eigenvalues_from_connection(C)
        stable = (len(E) >= 2 * B + 1)  # the recurrence of order B was found with a margin
        w = sorted([(abs(z), 2 * math.log2(abs(z)) if abs(z) > 0 else -99) for z in ev], reverse=True)
        results.append({"G": "".join(str(b) for b in G), "J": seq, "E": E, "B": B, "stable": stable,
                        "eig_abs": [round(a, 4) for a, _ in w], "eig_weight": [round(ww, 3) for _, ww in w],
                        "eig": [complex(z).__repr__() for z in ev]})
        rows.append((n, k, L, "".join(str(b) for b in G), seq, E, B, stable, [round(a, 3) for a, _ in w]))
    out[f"{n},{k},{L}"] = results
    print(f"n={n} k={k} L={L}: {len(reps)} classes, r up to {len(results[0]['J'])}, "
          f"B values {sorted(set(r['B'] for r in results))}, stable {sum(r['stable'] for r in results)}/{len(results)}, "
          f"{time.time()-t0:.0f}s", flush=True)
json.dump(out, open("results.json", "w"), indent=1)
with open("table.txt", "w") as f:
    for (n, k, L, G, seq, E, B, stable, w) in rows:
        f.write(f"n={n} k={k} L={L} G={G} J={seq} E={E} B={B} stable={stable} |eig|={w}\n")
print("done", time.time() - t0)
