# Loop 985-986. Residue-covering experiment for the coset model M_q.
# For x in one class x0 mod q, F(x) = floor(Y/x). Longest run of consecutive class members
# over which the residues F(x) mod q miss at least one residue (a periodic pattern f with
# f(F)=1, f(F+1)=0 is only possible while a residue is missing). Compare with the drift scale
# t* = x^(3/2)/(q sqrt(Y)) (steps of the class until the second-order drift shifts the residue by 1)
# and with the first-order scale (steps until an arithmetic progression with irrational step covers Z/q).
import sys, json, math, random
random.seed(1)
out = {}
for Y in (10**8, 10**10):
    A = int(math.isqrt(Y)); z = round(Y ** (1/3))
    for q in (2, 3, 5, 7):
        res = []
        for X in (z, 4*z, 16*z, A//4, A//2):
            if X >= A: continue
            # sample 40 random starting points near X, each class
            runs = []
            for _ in range(40):
                x0 = X + random.randrange(0, max(1, X//8))
                seen = set(); t = 0; x = x0
                while x <= A:
                    seen.add((Y // x) % q)
                    if len(seen) == q: break
                    t += 1; x += q
                runs.append(t)
            tstar = X ** 1.5 / (q * math.sqrt(Y))
            res.append({"X": X, "mean_run": sum(runs)/len(runs), "max_run": max(runs),
                        "drift_scale_tstar": tstar, "ratio_max_over_tstar": max(runs)/tstar})
        out[f"Y={Y},q={q}"] = res
        for r in res:
            print(f"Y={Y:.0e} q={q} X={r['X']:9d} mean_run={r['mean_run']:8.1f} max_run={r['max_run']:6d} t*={r['drift_scale_tstar']:9.2f} max/t*={r['ratio_max_over_tstar']:6.2f}")
json.dump(out, open("residue_runs.json", "w"), indent=1)
