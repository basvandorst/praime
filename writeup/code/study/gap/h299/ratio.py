"""Does sqrt(mean/median) of V reproduce 342's '4-16 % at median run length,
   over-predicts by 2.8 at long runs'?  342: median run length ~47."""
import math, random, statistics as st, json
def V(beta, n):
    s = float(n)
    for d in range(1, n):
        u = (d * beta) % 1.0
        s += 12.0 * (n - d) * (u * u - u + 1.0/6.0)
    return s
rng = random.Random(20261227)
out = {}
print("B is a SUM, so a prediction of E B^2 compared with a typical |B| is off by")
print("sqrt(mean/median) of V.  342 predicts E B^2; its runs have median length ~47.")
print(f"{'Y':>6} {'n':>5} {'mean V':>12} {'median V':>12} {'mean/med':>10} {'sqrt':>7}")
for Y, lab in ((10**10, '1e10'), (10**12, '1e12')):
    X = math.isqrt(Y)
    bs = [Y/(x*x) for x in rng.sample(range(X+1, 2*X+1), 4000)]
    for n in (20, 47, 100, 200, 500):
        vs = [V(b, n) for b in bs]
        me = sum(vs)/len(vs); md = st.median(vs)
        out[f"{lab}_{n}"] = dict(mean=me, median=md, ratio=me/md, sqrt=math.sqrt(me/md))
        print(f"{lab:>6} {n:5d} {me:12.3f} {md:12.3f} {me/md:10.3f} {math.sqrt(me/md):7.3f}")
json.dump(out, open('ratio.json','w'), indent=1)
