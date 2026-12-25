"""Long J(r) sequences by the factoring route (k = 1: r up to 13; k = 2: r up to 7), zeta fit, weight census."""
import sys, json, time, itertools, math, cmath
from fractions import Fraction
from lib_fact import J_window
from lib11 import berlekamp_massey, eigenvalues_from_connection

q = 2
RMAX = {1: 11, 2: 6, 3: 4}
cases = []
for n in (4, 5, 6, 7, 8):
    for k in range(1, n // 2):
        for L in range(k + 1, n // 2 + 1):
            if L < n - k:
                cases.append((n, k, L))
if len(sys.argv) > 1:
    cases = [c for c in cases if c[0] == int(sys.argv[1])]
prev = json.load(open("results.json"))
out = {}
t0 = time.time()
for (n, k, L) in cases:
    reps = []
    for bits in itertools.product((0, 1), repeat=n - k):
        reps.append([0] * k + list(bits) + [1])
    if len(reps) > 16:
        # the classes whose fit was unstable in the C-route run, then every (len/12)-th of the rest
        unst = [r_["G"] for r_ in prev.get(f"{n},{k},{L}", []) if not r_["stable"]]
        keep = [g for g in reps if "".join(map(str, g)) in unst][:10]
        rest = [g for g in reps if g not in keep]
        keep += rest[::max(1, len(rest) // 6)][:6]
        reps = keep
    res = []
    for G in reps:
        seq = [J_window(G, L, k, r) for r in range(1, RMAX[k] + 1)]
        E = [seq[i] - q ** ((i + 1) * k) for i in range(len(seq))]
        C, B = berlekamp_massey(E)
        ev = eigenvalues_from_connection(C)
        stable = len(E) >= 2 * B + 2
        weights = {}
        for z in ev:
            a = abs(z)
            w = round(2 * math.log2(a), 2) if a > 1e-9 else None
            weights[w] = weights.get(w, 0) + 1
        res.append({"G": "".join(map(str, G)), "J": seq, "E": E, "B": B, "stable": stable, "weights": weights,
                    "eig": [str(complex(round(z.real, 4), round(z.imag, 4))) for z in ev]})
    out[f"{n},{k},{L}"] = res
    # agreement with the C-enumeration route on the overlap
    agree = True
    for a, b in zip(res, prev.get(f"{n},{k},{L}", [])):
        m = min(len(a["J"]), len(b["J"]))
        if a["J"][:m] != b["J"][:m]:
            agree = False
    Bs = [r_["B"] for r_ in res]
    print(f"n={n} k={k} L={L}: classes {len(reps)}, r<= {RMAX[k]}, B min/median/max {min(Bs)}/{sorted(Bs)[len(Bs)//2]}/{max(Bs)}, "
          f"stable {sum(r_['stable'] for r_ in res)}/{len(res)}, agrees with C-route: {agree}, {time.time()-t0:.0f}s", flush=True)
json.dump(out, open(f"results2_{sys.argv[1] if len(sys.argv) > 1 else 'all'}.json", "w"), indent=1)
