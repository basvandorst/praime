import math
from collections import Counter
from analyze import parse, sigma
from kt import I
A = [1, 2.0, 4.0, 4.6685, 6.0055, 7.0136, 7.9195, 9.0173, 9.9913, 11.0063]
DELTA = [1.0, 2.0, 0.6685, 1.3370, 1.0082, 0.9058, 1.0978, 0.9740]
def vr_pred(D, j):
    k = D + j
    Ip = I(k) - (1 if j == 0 else 0)
    Phi = 2 ** D - 1
    if j <= 2: return 1 - Ip / Phi
    return 1 - Ip / Phi + I(k) / 2 ** k * (2 ** j - A[j])
def corr(x, y):
    n = len(x); mx = sum(x) / n; my = sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y)); sx = math.sqrt(sum((a - mx) ** 2 for a in x)); sy = math.sqrt(sum((b - my) ** 2 for b in y))
    return sxy / (sx * sy)
BANDS = {17: {3: (.0020, .0046), 4: (.0084, .0196), 5: (.0276, .0644), 6: (.065, .20)},
         18: {3: (.0016, .0038), 4: (.0065, .0153), 5: (.022, .052), 6: (.057, .171)}}
M4 = {17: (24, 25, 250, 430), 18: (25, 26, 45, 100)}
verdict = {}
def rec(law, ok, msg):
    verdict.setdefault(law, []).append(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {law}: {msg}")
for D in (18, 17):
    rows = parse(f'test2/irr_{D}.txt')
    N = len(rows)
    Phi = 2 ** D - 1
    print(f"=== D={D} N={N} unfilled {sum(1 for r in rows if r['M'] < 0)}")
    idx = {}; c = 0
    for k in range(D, D + 7):
        for k2 in range(k + 1, D + 8):
            idx[(k - D, k2 - D)] = c; c += 1
    tol = 0.02 if D == 17 else 0.04
    worst = 0; npairs = 0; fails = []
    for (a, b), i in idx.items():
        vals = [r['CV'][i] for r in rows]
        if any(v != v for v in vals): continue
        mu = sum(vals) / N
        npairs += 1
        worst = max(worst, abs(mu + DELTA[b]))
        if abs(mu + DELTA[b]) > tol: fails.append(((a, b), round(mu, 4)))
    rec('M1', not fails, f"{npairs} pairs, max |mean + delta| {worst:.4f} (tol {tol}); fails {fails}")
    w = max(abs(r['VRE'][D + j] - vr_pred(D, j)) for r in rows for j in range(3))
    rec('M2', w < 2e-5, f"j=0..2 exact, max per-modulus diff {w:.2e}")
    for j in range(3, 8):
        v = [r['VRE'][D + j] for r in rows]
        if any(x != x for x in v): continue
        mu = sum(v) / N
        rec('M2', abs(mu - vr_pred(D, j)) <= 0.0015, f"j={j} VR {mu:.5f} pred {vr_pred(D, j):.5f} diff {mu - vr_pred(D, j):+.5f}")
    for j in range(2, 8):
        n = D + j
        o = sum(r['obsE'][n] for r in rows) / N
        m = {key: sum(r[key + 'E'][n] for r in rows) / N for key in ('U', 'S1', 'S3', 'KT', 'ST')}
        st = m['ST']
        print(f"    j={j} n={n} obs {o:.3f} ST {st:.3f} U {m['U']:.3f} S3 {m['S3']:.3f} KT {m['KT']:.3f} deficit {1 - o / st if st else float('nan'):.4f}")
        if j <= 6:
            best = min(m, key=lambda key: abs(m[key] - o))
            rec('M3', best == 'ST', f"j={j} best model {best}")
        if j in BANDS[D]:
            lo, hi = BANDS[D][j]
            rec('M3', lo <= 1 - o / st <= hi, f"j={j} deficit {1 - o / st:.4f} in [{lo}, {hi}]")
    cM = Counter(r['M'] for r in rows)
    mode, hi, lo_c, hi_c = M4[D]
    rec('M4', cM.most_common(1)[0][0] == mode and lo_c <= cM.get(hi, 0) <= hi_c and max(cM) <= hi,
        f"M counts {dict(sorted(cM.items()))}; modal pred {mode}, count M={hi} band [{lo_c}, {hi_c}]")
    G = sum(r['obsGE'][D - 1] - r['obsGE'][D + 1] for r in rows)
    sp = {r['m']: r for r in rows}
    pairs = [(r, sp[sigma(r['m'])]) for r in rows if sigma(r['m']) in sp and sigma(r['m']) != r['m']]
    rec('M7', G == 0 and all(a['obs'] == b['obs'] for a, b in pairs), f"G hits at D, D+1: {G}; sigma pairs identical {sum(a['obs'] == b['obs'] for a, b in pairs)}/{len(pairs)}")
    if D == 17:
        seen = set(); uniq = []
        for r in rows:
            if r['m'] in seen: continue
            seen.add(r['m']); seen.add(sigma(r['m'])); uniq.append(r)
        W = Phi - sum(I(k) for k in range(1, D))
        bands = {3: (0.70, 0.85), 4: (0.48, 0.68), 5: (0.15, 0.45)}
        for j in (3, 4, 5):
            n = D + j
            preds, obs, stp = [], [], []
            for r in uniq:
                nu = V = 0
                for k in range(D, n + 1):
                    mu = (I(k) - (1 if k == D else 0)) / Phi
                    nu += mu; V += mu * r['VRE'][k]
                    for k0 in range(D, k):
                        mu0 = (I(k0) - (1 if k0 == D else 0)) / Phi
                        V += 2 * mu0 * r['CV'][idx[(k0 - D, k - D)]] / k
                rho = V / nu
                preds.append(W * math.exp(nu / (1 - rho) * math.log(rho)))
                obs.append(r['obsE'][n]); stp.append(r['STE'][n])
            c1, c2 = corr(obs, preds), corr(obs, stp)
            lo, hi = bands[j]
            rec('M5', lo <= c1 <= hi, f"j={j} corr(obs, per-modulus 2nd-moment model) {c1:+.4f} in [{lo}, {hi}] ({len(uniq)} orbits)")
            rec('M5', abs(c2) < 0.06, f"j={j} corr(obs, ST) {c2:+.4f}")
        fm = sum(r['fm'] for r in rows); fx = sum(r['FX'][0] for r in rows)
        rec('M6', 1.002 <= fm / fx <= 1.008, f"Frobenius {fm} / {fx:.1f} = {fm / fx:.5f}")
print("=== summary")
for law in sorted(verdict):
    print(f"  {law}: {sum(verdict[law])}/{len(verdict[law])}")
