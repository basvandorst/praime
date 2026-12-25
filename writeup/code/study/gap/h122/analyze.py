import json, numpy as np, math, sympy
for fn, Y in [('mix_100000000_10.json', 1e8), ('mix_1000000000_10.json', 1e9)]:
    R = json.load(open(fn)); T = Y ** (1/6)
    V = np.array([r['V_true'] for r in R], float); mu = np.array([r['mu_model'] for r in R]); P = np.array([r['P'] for r in R]); M = np.array([r['Mix'] for r in R])
    Vm = np.array([r['V_model'] for r in R], float)
    dev = V - mu; devm = Vm - mu
    print(f"Y={Y:.0e} T={T:.1f} Y^(1/3)lnY={Y**(1/3)*math.log(Y):.0f} Y^0.315={Y**0.315:.0f}")
    print(f"  V-mu: mean {dev.mean():.1f} sd {dev.std():.1f} ({dev.std()/T:.2f} T); model V-mu sd {devm.std():.1f}; P sd {P.std():.1f} ({P.std()/T:.2f} T), Mix sd {M.std():.1f} ({M.std()/T:.2f} T), max|Mix| {abs(M).max():.1f}")
    print(f"  corr(V-mu,P)={np.corrcoef(dev,P)[0,1]:.2f} corr(V-mu,Mix)={np.corrcoef(dev,M)[0,1]:.2f} corr(P,Mix)={np.corrcoef(P,M)[0,1]:.2f}; var shares: P {P.var()/devm.var():.2f} Mix {M.var()/devm.var():.2f} 2cov {2*np.cov(P,M)[0,1]/devm.var():.2f}")
    print(f"  |Mix|/(Y^(1/3)lnY) max {abs(M).max()/(Y**(1/3)*math.log(Y)):.4f}; |Mix|/Y^(1/6) rms {np.sqrt((M**2).mean())/T:.2f}; mu/law {mu[0]/R[0]['law']:.3f}")
    # per q: rms of Mix_q over the 10 Y, vs count
    qs = sorted(int(q) for q in R[0]['perq'])
    rows = []
    for q in qs:
        c = R[0]['perq'][str(q)]['count']; mq = np.array([r['perq'][str(q)]['Mix_q'] for r in R]); pq = np.array([r['perq'][str(q)]['P_q'] for r in R])
        rows.append((q, c, np.sqrt((mq**2).mean()), abs(mq).max(), np.sqrt((pq**2).mean())))
    rows.sort(key=lambda t: -t[2])
    print("  top-8 q by rms Mix_q: q, count, rms Mix_q, max|Mix_q|, rms P_q, rms/sqrt(count), d(q)sqrt(q)ceil(count/phi(q))")
    for q, c, rm, mx, rp in rows[:8]:
        print(f"    {q:4d} {c:5d} {rm:6.2f} {mx:6.2f} {rp:6.2f} {rm/math.sqrt(c):.2f} {sympy.divisor_count(q)*math.sqrt(q)*math.ceil(c/sympy.totient(q)):.0f}")
    tot = sum(c for _, c, _, _, _ in rows); big = sum(c for q, c, _, _, _ in rows if q > Y ** (1/18))
    print(f"  directions total {tot}; with q > Y^(1/18)={Y**(1/18):.1f}: {big} ({big/tot:.2f}); sum over q of rms Mix_q = {sum(r[2] for r in rows):.0f}, sqrt(sum rms^2) = {math.sqrt(sum(r[2]**2 for r in rows)):.1f}")
