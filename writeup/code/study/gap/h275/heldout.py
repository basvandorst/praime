"""h275: held-out clause P7 -- (9,5) at 200 random y, and (11,3) full sweep."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from field import Fq
from walsh import all_tuples, theta_vals, walsh_brute, walsh_cascade

def run(q, n, n_y=None, seed=20261227):
    F = Fq(q); B = all_tuples(F, n); FV = theta_vals(F, B)
    if n_y is None:
        Y = B
    else:
        rng = np.random.default_rng(seed)
        Y = B[rng.choice(B.shape[0], size=n_y, replace=False)]
    form = bent = nonrat = 0; mods = set()
    for r in range(Y.shape[0]):
        y = Y[r]
        wb, m2, rat = walsh_brute(F, n, B, FV, y)
        if not rat: nonrat += 1
        else:
            mods.add(m2)
            if m2 != q ** n: bent += 1
        if walsh_cascade(F, n, [int(v) for v in y]) != wb: form += 1
    return {"q": q, "n": n, "n_y": int(Y.shape[0]), "sampled": n_y is not None,
            "seed": seed if n_y else None, "form_failures": form,
            "bent_failures": bent, "nonrational": nonrat,
            "modsq_values": sorted(mods), "q^n": q ** n}

if __name__ == "__main__":
    out = []
    for args in [(9, 5, 200), (11, 3, None)]:
        r = run(*args); out.append(r)
        print("HELD OUT q=%-2d n=%d  y=%-5d form_fail=%d bent_fail=%d  |W|^2 in %s (q^n=%d)"
              % (r["q"], r["n"], r["n_y"], r["form_failures"], r["bent_failures"],
                 r["modsq_values"], r["q^n"]))
    json.dump(out, open("heldout.json", "w"), indent=1)
