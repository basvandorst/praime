import sys, math, glob, os
from collections import defaultdict, Counter


def parse(path):
    rows = []
    for line in open(path):
        parts = line.split('|')
        h = parts[0].split()
        r = dict(m=int(h[0]), D=int(h[1]), Phi=int(h[2]), irr=int(h[3]), M=int(h[4]), lastA=int(h[5]), lastP=int(h[6]),
                 fm=int(h[7]), fe=float(h[8]), nG=int(h[9]))
        for p in parts[1:]:
            t = p.split()
            r[t[0]] = [float(x) for x in t[1:]]
        D = r['D']
        r['obsE'] = {D - 1 + i: v for i, v in enumerate(r['obs'])}
        r['obsGE'] = {D - 1 + i: v for i, v in enumerate(r['obsG'])}
        for key in ('U', 'S1', 'S3', 'S3G', 'LPU', 'LPS1', 'LPS3', 'KT', 'ST', 'LPKT', 'LPST', 'VR', 'STG'):
            r[key + 'E'] = {D + i: v for i, v in enumerate(r[key])}
        rows.append(r)
    return rows


def recip(m):
    D = m.bit_length() - 1
    return int(bin(m)[2:][::-1], 2)


def sigma(m):
    res = 0
    D = m.bit_length() - 1
    pw = 1
    for i in range(D + 1):
        if (m >> i) & 1:
            res ^= pw
        pw = pw ^ (pw << 1)
    return res


def mdist(rows, key):
    D = rows[0]['D']
    nmax = max(rows[0][key + 'E'])
    dist = defaultdict(float)
    for r in rows:
        prev = 0.0
        for n in range(D, nmax + 1):
            c = math.exp(r[key + 'E'][n])
            dist[n] += c - prev
            prev = c
    return {n: v / len(rows) for n, v in dist.items()}


def report(rows, label):
    D = rows[0]['D']
    N = len(rows)
    print(f"=== {label} D={D} moduli={N}")
    bad = [r for r in rows if r['M'] < 0]
    if bad:
        print("  UNFILLED:", len(bad))
    rows = [r for r in rows if r['M'] >= 0]
    nmax = max(r['M'] for r in rows)
    print("  n   obsE      U        S1       S3       KT       ST    var(obs-ST)/ST  fracG_obs fracG_ST  classVR  (D-1)/n")
    for n in range(D, nmax + 1):
        o = sum(r['obsE'][n] for r in rows) / N
        u = sum(r['UE'][n] for r in rows) / N
        s1 = sum(r['S1E'][n] for r in rows) / N
        s3 = sum(r['S3E'][n] for r in rows) / N
        ku = sum(r['KTE'][n] for r in rows) / N
        sk = sum(r['STE'][n] for r in rows) / N
        vrs = [r['VRE'][n] for r in rows if r['VRE'][n] == r['VRE'][n]]
        cvr = sum(vrs) / len(vrs) if vrs else float('nan')
        dif = [r['obsE'][n] - r['STE'][n] for r in rows]
        md = sum(dif) / N
        vr = sum((x - md) ** 2 for x in dif) / max(N - 1, 1)
        og = sum(r['obsGE'][n] for r in rows)
        oe = sum(r['obsE'][n] for r in rows)
        sg = sum(r['STGE'][n] for r in rows)
        se = sum(r['STE'][n] for r in rows)
        print(f"  {n:2d} {o:9.3f} {u:9.3f} {s1:9.3f} {s3:9.3f} {ku:9.3f} {sk:9.3f}  {vr / max(sk, 1e-9):6.3f}   {og / max(oe, 1e-9):.4f}  {sg / max(se, 1e-9):.4f}  {cvr:.4f}  {(D - 1) / n:.4f}")
    cM = Counter(r['M'] for r in rows)
    du, ds1, ds3 = mdist(rows, 'LPU'), mdist(rows, 'LPS1'), mdist(rows, 'LPS3')
    dku, dsk = mdist(rows, 'LPKT'), mdist(rows, 'LPST')
    print("  M distribution: n obs | U S1 S3 KT ST (expected counts)")
    for n in sorted(set(cM) | {k for k, v in dsk.items() if v * N > 0.05}):
        print(f"   {n:2d} {cM.get(n, 0):5d} | {du.get(n, 0) * N:8.2f} {ds1.get(n, 0) * N:8.2f} {ds3.get(n, 0) * N:8.2f} {dku.get(n, 0) * N:8.2f} {dsk.get(n, 0) * N:8.2f}")
    mo = sum(r['M'] for r in rows) / N
    mean = lambda d: sum(n * v for n, v in d.items())
    print(f"  mean M obs {mo:.4f}  U {mean(du):.4f}  S1 {mean(ds1):.4f}  S3 {mean(ds3):.4f}  KT {mean(dku):.4f}  ST {mean(dsk):.4f}")
    lastG = sum(1 for r in rows if (r['lastA'] & 1) and bin(r['lastA']).count('1') % 2)
    print(f"  last class in G (a=1 mod t(t+1)): {lastG}/{N}")
    if rows[0]['irr']:
        fm = sum(r['fm'] for r in rows); fe = sum(r['fe'] for r in rows); fx = sum(r['FX'][0] for r in rows)
        print(f"  Frobenius a vs a^2 same least degree: obs {fm} chance(hist) {fe:.1f} ratio {fm / fe:.4f}; ST-model expectation {fx:.1f} ratio {fm / fx:.4f}")
        byM = {r['m']: r for r in rows}
        sig_ok = sig_n = rec_eq = rec_n = recM = 0
        for r in rows:
            s = byM.get(sigma(r['m']))
            if s and s['m'] != r['m']:
                sig_n += 1
                sig_ok += s['obs'] == r['obs']
            q = byM.get(recip(r['m']))
            if q and q['m'] != r['m']:
                rec_n += 1
                rec_eq += q['obs'] == r['obs']
                recM += q['M'] == r['M']
        print(f"  sigma: identical least-degree histograms {sig_ok}/{sig_n};  reciprocal: identical histograms {rec_eq}/{rec_n}, equal M {recM}/{rec_n}")


if __name__ == '__main__':
    for path in sys.argv[1:]:
        rows = parse(path)
        report(rows, os.path.basename(path))
