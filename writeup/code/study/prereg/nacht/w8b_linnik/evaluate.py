import sys, math
from collections import Counter
from analyze import parse, mdist, sigma, recip
from kt import I

A = [1, 2.0, 4.0, 4.6685, 6.0055, 7.0136, 7.9195, 9.0173, 9.9913, 11.0063]
def vr_pred(D, j):
    k = D + j
    Ip = I(k) - (1 if j == 0 else 0)
    Phi = 2 ** D - 1
    if j <= 2: return 1 - Ip / Phi
    return 1 - Ip / Phi + I(k) / 2 ** k * (2 ** j - A[j])
BANDS = {3: (0.985, 1.0), 4: (0.93, 1.0), 5: (0.75, 1.0), 6: (0.30, 1.0)}
G_PRED = {13: (.2245, .2225), 14: (.2287, .2272), 15: (.2325, .2315), 16: (.2352, .2344)}
ST_MEAN = {13: 19.3172, 14: 20.8032, 15: 21.9998, 16: 23.0108}
MODE = {13: 19, 14: 21, 15: 22, 16: 23}
ratios = {4: {}, 5: {}}
verdict = {}
def rec(law, ok, msg):
    verdict.setdefault(law, []).append(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {law}: {msg}")
for D in range(13, 17):
    rows = parse(f'test/irr_{D}.txt')
    N = len(rows)
    print(f"=== D={D} N={N}, unfilled moduli: {sum(1 for r in rows if r['M'] < 0)}")
    Ghits = sum((r['obsGE'][D - 1] - r['obsGE'][D + 1]) for r in rows)
    rec('L1a', Ghits == 0, f"G hits at degrees D, D+1: {Ghits}")
    worst = 0
    for r in rows:
        for j in range(3):
            worst = max(worst, abs(r['VRE'][D + j] - vr_pred(D, j)))
    rec('L1b', worst < 2e-5, f"max |VR - (1 - I'/Phi)| at j=0..2: {worst:.2e}")
    byM = {r['m']: r for r in rows}
    sp = [(r, byM[sigma(r['m'])]) for r in rows if sigma(r['m']) in byM and sigma(r['m']) != r['m']]
    rec('L1c', all(a['obs'] == b['obs'] for a, b in sp), f"sigma pairs identical {sum(a['obs'] == b['obs'] for a, b in sp)}/{len(sp)}")
    for j in range(3, 7):
        k = D + j
        v = [r['VRE'][k] for r in rows if r['VRE'][k] == r['VRE'][k]]
        if len(v) < N: continue
        mu = sum(v) / N
        rec('L2', abs(mu - vr_pred(D, j)) <= 0.003, f"j={j} VR obs {mu:.5f} pred {vr_pred(D, j):.5f} diff {mu - vr_pred(D, j):+.5f}  (KR (D-1)/k = {(D - 1) / k:.4f})")
        if j == 3:
            rec('L2', abs(mu - (D - 1) / k) > 0.02, f"KR rank miss at j=3: {abs(mu - (D - 1) / k):.4f}")
    for j in range(2, 8):
        n = D + j
        o = sum(r['obsE'][n] for r in rows) / N
        m = {key: sum(r[key + 'E'][n] for r in rows) / N for key in ('U', 'S1', 'S3', 'KT', 'ST')}
        st = m['ST']
        dif = [r['obsE'][n] - r['STE'][n] for r in rows]
        md = sum(dif) / N
        sd = math.sqrt(sum((x - md) ** 2 for x in dif) / (N - 1) / (N / 2))
        line = f"j={j} n={n} obs {o:.3f} ST {st:.3f} (sd of obs mean {sd:.3f}) U {m['U']:.3f} S1 {m['S1']:.3f} S3 {m['S3']:.3f} KT {m['KT']:.3f} obs/ST {o / st if st else float('nan'):.4f}"
        print("   ", line)
        if st < 0.05: continue
        if j >= 2:
            best = min(m, key=lambda key: abs(m[key] - o))
            rec('L3a', best == 'ST', f"j={j} best model {best}")
        if j >= 3:
            rec('L3b', o < st, f"j={j} obs < ST")
            if j in BANDS and (j < 6 or st >= 1):
                lo, hi = BANDS[j]
                rec('L3c', lo <= o / st <= hi, f"j={j} obs/ST {o / st:.4f} in [{lo}, {hi}]")
            if j in ratios: ratios[j][D] = o / st
    cM = Counter(r['M'] for r in rows)
    d = mdist(rows, 'LPST'); du = mdist(rows, 'LPU'); ds3 = mdist(rows, 'LPS3')
    mo = sum(r['M'] for r in rows) / N
    mst = sum(n * v for n, v in d.items()); mu_ = sum(n * v for n, v in du.items()); ms3 = sum(n * v for n, v in ds3.items())
    print(f"    M observed: {dict(sorted(cM.items()))}; ST expected: " + ', '.join(f"{n}: {v * N:.1f}" for n, v in sorted(d.items()) if v * N > 0.05))
    rec('L4a', cM.most_common(1)[0][0] == MODE[D], f"modal M {cM.most_common(1)[0][0]} (pred {MODE[D]})")
    rec('L4b', ST_MEAN[D] - 0.30 <= mo <= ST_MEAN[D] + 0.05, f"mean M {mo:.4f} vs ST {ST_MEAN[D]:.4f}")
    mx = max(cM)
    ok = mx <= D + 8
    if D == 16: ok = ok and 1 <= cM.get(24, 0) <= 60
    rec('L4c', ok, f"max M {mx} (D+{mx - D}); count M=D+8: {cM.get(D + 8, 0)}")
    rec('L4d', abs(mst - mo) < min(abs(mu_ - mo), abs(ms3 - mo)), f"|ST-obs| {abs(mst - mo):.4f}, |U-obs| {abs(mu_ - mo):.4f}, |S3-obs| {abs(ms3 - mo):.4f}")
    for i, j in enumerate((3, 4)):
        n = D + j
        og = sum(r['obsGE'][n] for r in rows) / sum(r['obsE'][n] for r in rows)
        rec('L5', abs(og - G_PRED[D][i]) <= 0.01, f"j={j} G share {og:.4f} pred {G_PRED[D][i]}")
    fm = sum(r['fm'] for r in rows); fx = sum(r['FX'][0] for r in rows)
    rec('L6', 1.0 <= fm / fx <= 1.02, f"Frobenius matches {fm} / ST {fx:.1f} = {fm / fx:.4f}")
    rp = [(r, byM[recip(r['m'])]) for r in rows if recip(r['m']) in byM and recip(r['m']) != r['m']]
    same = sum(a['obs'] == b['obs'] for a, b in rp)
    rec('L7', same < 0.03 * len(rp), f"reciprocal pairs identical histograms {same}/{len(rp)}, equal M {sum(a['M'] == b['M'] for a, b in rp)}")
    crow = parse(f'test/comp_{D}.txt')
    Nc = len(crow)
    for n in range(D + 1, D + 5):
        o = sum(r['obsE'][n] for r in crow) / Nc
        m = {key: sum(r[key + 'E'][n] for r in crow) / Nc for key in ('U', 'S1', 'S3', 'KT', 'ST')}
        rec('L8a', abs(m['S3'] - o) < min(abs(m['U'] - o), abs(m['S1'] - o)), f"composite n={n} obs {o:.2f} U {m['U']:.2f} S1 {m['S1']:.2f} S3 {m['S3']:.2f} ST {m['ST']:.2f}")
    mc = sum(r['M'] for r in crow if r['M'] > 0) / Nc
    rec('L8b', mc < mo, f"composite mean M {mc:.3f} vs prime {mo:.3f} (unfilled composites {sum(1 for r in crow if r['M'] < 0)})")
for j in (4, 5):
    ds = sorted(ratios[j])
    ok = all(ratios[j][ds[i + 1]] >= ratios[j][ds[i]] - 0.005 for i in range(len(ds) - 1))
    rec('L3d', ok, f"j={j} obs/ST by D: " + ', '.join(f"{D}: {ratios[j][D]:.4f}" for D in ds))
print("=== summary")
for law in sorted(verdict):
    v = verdict[law]
    print(f"  {law}: {sum(v)}/{len(v)} clauses pass")
