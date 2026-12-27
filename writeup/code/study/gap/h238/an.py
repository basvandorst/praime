#!/usr/bin/env python3
"""h238 analysis: the registered clauses, from the json of mine.py."""
import json, math, sys
import numpy as np

V_CONST = 0.1572


def load(p):
    r = json.load(open(p))
    R = r['rows']
    d = dict(Ye=r['Ye'], mode=r['mode'], n=len(R), tries=r['tries'], mu_law=r['mu_law'],
             V=np.array([x['V_true'] for x in R], float),
             Vm=np.array([x['V_model'] for x in R], float),
             nD=np.array([x['nD'] for x in R], float),
             part=np.array([x['nD_part'] for x in R], float),
             mis=np.array([x['n_mis'] for x in R], float),
             sgn=np.array([x['sgn_E'] for x in R], float),
             dtot=np.array([x['dtot'] for x in R], float),
             Y=np.array([x['Y'] for x in R], float),
             wheel=np.array([x['wheel'] for x in R], bool))
    # detrend the Y^(1/3) drift across the span
    c = np.polyfit(d['Y'] ** (1 / 3.0), d['V'], 1)
    d['S'] = d['V'] - np.poly1d(c)(d['Y'] ** (1 / 3.0))
    d['E'] = d['V'] - d['Vm']
    d['sd_base'] = math.sqrt(V_CONST * d['V'].mean())
    return d


def report(d):
    n = d['n']; S = d['S']; nD = d['nD']; E = d['E']
    sd = S.std(ddof=1)
    print(f"\n=== Ye={d['Ye']} mode={d['mode']} n={n} draws/accept={d['tries']/n:.2f}")
    print(f"V_true {d['V'].mean():.3f}  V_model {d['Vm'].mean():.3f}  mu_law {d['mu_law']:.2f}  "
          f"sd(S) {sd:.3f}  sd_base {d['sd_base']:.3f}  v={sd**2/d['V'].mean():.4f}")
    print(f"nD mean {nD.mean():.4f} (parts Y-1,Y,Y+1 = {d['part'].mean(0).round(4)})  "
          f"n_mis mean {d['mis'].mean():.4f} max {int(d['mis'].max())}  C1: {d['mis'].mean():.4f} <= "
          f"{0.5*nD.mean():.4f} -> {d['mis'].mean() <= 0.5*nD.mean()}")
    # C2: slope of E on nD
    b, a0 = np.polyfit(nD, E, 1)
    res = E - (b * nD + a0)
    se = res.std(ddof=2) / (nD.std(ddof=1) * math.sqrt(n - 1))
    print(f"C2: beta(E on nD) = {b:+.4f} +- {se:.4f}  |beta|<=0.5:{abs(b) <= 0.5}  beta<0:{b < 0}")
    bS, _ = np.polyfit(nD, S, 1)
    resS = S - np.poly1d([bS, _])(nD)
    seS = resS.std(ddof=2) / (nD.std(ddof=1) * math.sqrt(n - 1))
    print(f"    beta(S on nD)  = {bS:+.4f} +- {seS:.4f}   ratio |beta|*10/sd_base = "
          f"{abs(b)*10/d['sd_base']:.4f} (C3 at 1e8: < 0.25)")
    # mismatch per divisor, by member
    for i, nm in enumerate(['Y-1', 'Y', 'Y+1']):
        bi, _ = np.polyfit(d['part'][:, i], d['mis'], 1)
        print(f"    slope n_mis on nD({nm}) = {bi:+.4f}")
    # C4: bins
    print("C4 bins:")
    for lab, sel in [('0', nD == 0), ('1', nD == 1), ('2', nD == 2), ('3', nD == 3),
                     ('4', nD == 4), ('>=5', nD >= 5)]:
        k = int(sel.sum())
        if k < 30:
            print(f"    nD={lab}: n={k} (skipped)"); continue
        print(f"    nD={lab}: n={k:5d} mean S {S[sel].mean():+.3f} sd {S[sel].std(ddof=1):.3f} "
              f"(ratio {S[sel].std(ddof=1)/sd:.3f}) mean n_mis {d['mis'][sel].mean():.3f} "
              f"mean E {E[sel].mean():+.4f}")
    ratios = [S[sel].std(ddof=1) / sd for sel in [nD == 0, nD == 1, nD == 2, nD == 3] if sel.sum() >= 100]
    print(f"    C4 max|ratio-1| = {max(abs(r-1) for r in ratios):.4f} (<=0.15: {max(abs(r-1) for r in ratios) <= 0.15})")
    # C5: inside nD == 0, split by dtot
    sel = nD == 0
    if sel.sum() >= 100:
        dt = d['dtot'][sel]; s0 = S[sel]; m = np.median(dt)
        lo, hi = s0[dt <= m], s0[dt > m]
        diff = hi.mean() - lo.mean()
        sed = math.sqrt(hi.var(ddof=1) / hi.size + lo.var(ddof=1) / lo.size)
        print(f"C5: nD=0 n={sel.sum()} dtot median {m:.0f}; mean S low/high = {lo.mean():+.3f}/{hi.mean():+.3f}"
              f"  diff {diff:+.3f} +- {sed:.3f} = {abs(diff)/sed:.2f} sigma (<3: {abs(diff)/sed < 3})")
    # C6: three consecutive all odd
    print(f"C6: sampled Y with Y-1,Y,Y+1 all odd: 0 by parity (exact) -> "
          f"{int((d['Y'] % 2 == 1).sum())} odd Y of {n}, each with two even neighbours")


if __name__ == '__main__':
    ds = [load(p) for p in sys.argv[1:]]
    for d in ds:
        report(d)
    r = [d for d in ds if d['mode'] == 'rand']
    w = [d for d in ds if d['mode'] == 'wheel']
    for a in r:
        for b in w:
            if a['Ye'] == b['Ye']:
                print(f"\nC7/C8 at 1e{a['Ye']}: nD wheel/rand = {b['nD'].mean()/a['nD'].mean():.4f} "
                      f"({b['nD'].mean():.4f} / {a['nD'].mean():.4f});  n_mis wheel/rand = "
                      f"{b['mis'].mean()/a['mis'].mean():.4f};  frac nD=0 wheel {np.mean(b['nD'] == 0):.4f} "
                      f"rand {np.mean(a['nD'] == 0):.4f};  draws/accept {b['tries']/b['n']:.2f}")
