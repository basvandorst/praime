"""Idee 1: rijen-ggd. ggd(sqrt n_i, sqrt n_j) > 1 lost beide rijen op. Plus simulatie priempool."""
import math, sys, random, time
sys.path.insert(0, '.')
from r14_common import RIJEN, priemen
t0 = time.time()
ms = [math.isqrt(n) for n, f in RIJEN]
opgelost = {}
for i, a in enumerate(ms):
    for j, b in enumerate(ms):
        if i < j:
            g = math.gcd(a, b)
            if g > 1:
                for m in (a, b):
                    opgelost[m] = (g + m//g)//2
print("ggd-paren:", [(a, b, math.gcd(a, b)) for i, a in enumerate(ms) for b in ms[i+1:] if math.gcd(a, b) > 1])
for (n, f), m in zip(RIJEN, ms):
    print(f"  n={n:6d} sqrt n={m:3d}: {'f='+str(opgelost[m])+' via ggd' if m in opgelost else 'geen gedeelde priem: niet afleidbaar'}  (echt {f}) {'OK' if opgelost.get(m, f) == f else 'FOUT'}")
print(f"  opgelost {len(opgelost)}/7 in {1e6*(time.time()-t0):.0f} µs; 13225 volgt uit ggd(115, 65) = 5, anders dan ronde 10 beweerde (additiviteit had drie rijen nodig).")
# simulatie: pool van s oneven priemen, k rijen = willekeurige paren
random.seed(2); P = [p for p in priemen(300) if p > 2]
print("simulatie: maker met priempool s, k willekeurige rijen (paren uit de pool): fractie rijen oplosbaar via ggd / verwacht aantal rijen tot alles oplosbaar")
for s in (5, 7, 10, 20, 50):
    pool = P[:s]
    for k in (3, 5, 7, 10, 20):
        tot = 0; runs = 2000
        for _ in range(runs):
            rows = [tuple(sorted(random.sample(pool, 2))) for _ in range(k)]
            cnt = {}
            for p, q in rows: cnt[p] = cnt.get(p, 0)+1; cnt[q] = cnt.get(q, 0)+1
            tot += sum(1 for p, q in rows if cnt[p] > 1 or cnt[q] > 1)/k
        # rijen tot alles oplosbaar
        tt = 0
        for _ in range(300):
            rows = []; cnt = {}
            while True:
                r = tuple(sorted(random.sample(pool, 2))); rows.append(r)
                for x in r: cnt[x] = cnt.get(x, 0)+1
                if len(rows) >= 2 and all(cnt[p] > 1 or cnt[q] > 1 for p, q in rows): break
            tt += len(rows)
        print(f"  s={s:2d} k={k:2d}: fractie oplosbaar {tot/runs:.3f}; " + (f"rijen tot alles oplosbaar {tt/300:.1f}" if k == 3 else ""))
print(f"tijd {time.time()-t0:.1f}s")
