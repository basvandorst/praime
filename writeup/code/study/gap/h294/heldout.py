"""h294 HELD-OUT scale 1e12: clauses H1-H6, verdict hashed first."""
import sys, os, json, random
_D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_D, '..', 'h280')); sys.path.insert(0, _D)
import numpy as np
from pairs import SEED, passages
from control import farey, zscore

rnd = random.Random(SEED)
for _ in range(24): rnd.randrange(10**9, 12*10**8)   # burn main-scale draws
Ys = [rnd.randrange(10**12, 12*10**11) for _ in range(4)]
rng = np.random.default_rng(SEED + 9)
rows = []
for Y in Ys:
    k, n, j, B, c0, d = passages(Y)
    xc = d['xc'][d['narrow']]; X = d['X']
    o = np.argsort(xc)
    r6, _, z6 = zscore(k, B, o[:-1], o[1:], rng, nshuf=200)
    ia, ib = farey(k, j)
    r3, _, z3 = zscore(k, B, ia, ib, rng, nshuf=200)
    xr = np.argsort(np.argsort(xc)); dx = np.abs(xr[ia] - xr[ib])
    frac = (xc - X) / X; first = frac <= 0.125
    m_in = first[ia] & first[ib]; m_out = (~first[ia]) & (~first[ib])
    rin, _, _ = zscore(k, B, ia[m_in], ib[m_in], rng, nshuf=200)
    rout, _, _ = zscore(k, B, ia[m_out], ib[m_out], rng, nshuf=200)
    lags = {}
    for L in (2, 3, 5, 10):
        rl, _, zl = zscore(k, B, o[:-L], o[L:], rng, nshuf=200)
        lags["lag%d" % L] = {"rho_s": rl, "z": zl, "n": int(len(k) - L)}
    rows.append({"Y": int(Y), "N": int(len(k)),
                 "R6": {"rho_s": r6, "z": z6, "n": int(len(k)-1), "nu": 2.0*(len(k)-1)/len(k)},
                 "R3": {"rho_s": r3, "z": z3, "n": int(len(ia)), "nu": 2.0*len(ia)/len(k),
                        "frac_xadj": float((dx <= 5).mean()), "frac_samen": float((n[ia]==n[ib]).mean()),
                        "first8": rin, "rest": rout},
                 "lags": lags})
    print(Y, "N=%d | R6 %.4f z=%.2f | R3 %.4f z=%.2f xadj%%=%.3f samen%%=%.3f first8 %s rest %s | lags %s"
          % (len(k), r6, z6, r3, z3, rows[-1]['R3']['frac_xadj'], rows[-1]['R3']['frac_samen'],
             round(rin,4) if rin is not None else '--', round(rout,4) if rout is not None else '--',
             {L: round(v['rho_s'],4) for L,v in lags.items()}), flush=True)

def pool(key):
    tot = sum(r[key]['n'] for r in rows)
    return sum(r[key]['rho_s']*r[key]['n'] for r in rows)/tot, float(np.mean([r[key]['nu'] for r in rows])), tot
res = {}
print()
for key in ("R6", "R3"):
    rho, nu, tot = pool(key); res[key] = {"rho": rho, "nu": nu, "n": tot, "price": 1+rho*nu}
    print("1e12 %s: rho=%+.4f nu=%.2f  1+rho*nu=%.4f  amplitude x%.3f (n=%d)"
          % (key, rho, nu, 1+rho*nu, np.sqrt(abs(1+rho*nu)), tot))
lagp = {L: sum(r['lags'][L]['rho_s']*r['lags'][L]['n'] for r in rows)/sum(r['lags'][L]['n'] for r in rows)
        for L in ("lag2","lag3","lag5","lag10")}
print("pooled lags:", {L: round(v,4) for L,v in lagp.items()})
neg6 = sum(1 for r in rows if r['R6']['rho_s'] < 0)
print("\nH1 R6 negative at %d of 4; pooled z-equivalent from n=%d" % (neg6, res['R6']['n']))
print("H2 1+rho*nu = %.4f  -> %s" % (res['R6']['price'], "HOLDS [0.50,0.80]" if 0.50 <= res['R6']['price'] <= 0.80 else "FAILS"))
print("H3 lags:", "HOLDS" if all(abs(v) < 0.05 for v in lagp.values()) else "FAILS")
print("H4 |R3|<|R6|:", "HOLDS" if abs(res['R3']['rho']) < abs(res['R6']['rho']) else "FAILS")
print("H5 xadj>=0.85:", "HOLDS" if all(r['R3']['frac_xadj'] >= 0.85 for r in rows) else "FAILS")
print("H6 first8 more negative than rest at %d of 4" % sum(1 for r in rows
      if r['R3']['first8'] is not None and r['R3']['rest'] is not None and r['R3']['first8'] < r['R3']['rest']))
json.dump({"rows": rows, "pooled": res, "lags": lagp}, open("heldout.json","w"), indent=1)
