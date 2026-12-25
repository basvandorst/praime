"""Own instrumentation: per D_half call (s, N) from nextlog; pair-count hull share (pcv/evert);
row shares by s-class; check T1 (calls pair up as N, N-1 for s > sqrt(h); s<=R vs s>R)."""
import subprocess, random, math, json, sys
from collections import defaultdict
random.seed(82)
res = {}
for X, nstart in [(10**9, 50), (10**12, 20), (10**14, 6)]:
    cls = defaultdict(lambda: [0, 0, 0]); tot = dict(evert=0, eseg=0, pcv=0, pcs=0, pco=0, ops=0, pcn=0, q=0, dhv=0, dhs=0, calls=0)
    pairs_ok = 0; pairs_bad = 0; bigrows = 0; nonadj = []
    for i in range(nstart):
        p = X + random.randrange(int(X ** 0.6))
        out = subprocess.run(['./winpar', 'nextlog', str(p)], capture_output=True, text=True).stdout
        calls = []
        for line in out.splitlines():
            if line.startswith('DH '):
                f = line.split(); N = int(f[1]); eseg = int(f[2]); ops = int(f[4]); ev = int(f[5])
                s = round(math.sqrt(p / N)) if N > 0 else 0
                calls.append((s, N, ev, eseg))
                c = 's<=8' if s <= 8 else ('8<s<=100' if s <= 100 else 's>100')
                cls[c][0] += 1; cls[c][1] += ev; cls[c][2] += eseg
                tot['dhv'] += ev; tot['dhs'] += eseg; tot['calls'] += 1
                if s > X ** 0.25: bigrows += 1
            elif line.startswith('NEXT '):
                kv = dict(t.split('=') for t in line.split()[2:] if '=' in t)
                for k in ['eseg', 'evert', 'pcv', 'pcs', 'pco', 'ops', 'pcn']: tot[k] += int(kv[k])
                tot['q'] += int(kv['queries'])
        # pairing check: consecutive calls (N2, N1) with the same s: N2 - N1 == 1 expected for s > 8
        for a, b in zip(calls[0::2], calls[1::2]):
            if a[0] == b[0] and a[0] > 8:
                if a[1] - b[1] == 1: pairs_ok += 1
                else: pairs_bad += 1; nonadj.append((a[0], a[1], b[1]))
        if i < 2 and X == 10**9: print('sample calls (s, N, evert):', [(c[0], c[1], c[2]) for c in calls[:12]])
    V = tot['dhv']
    r = {k: {'calls': v[0], 'evert_share': round(v[1] / V, 5), 'eseg_share': round(v[2] / tot['dhs'], 5)} for k, v in cls.items()}
    r.update(total_evert=tot['evert'], dh_evert=V, paircount_evert=tot['pcv'], paircount_share_of_evert=round(tot['pcv'] / tot['evert'], 4),
             paircount_share_of_eseg=round(tot['pcs'] / tot['eseg'], 4), paircount_share_of_ops=round(tot['pco'] / tot['ops'], 4),
             paircounts=tot['pcn'], queries=tot['q'], big_rows=bigrows, pairs_adjacent=pairs_ok, pairs_nonadjacent=pairs_bad, nonadj_examples=nonadj[:5])
    res[str(X)] = r; print(X, json.dumps(r, indent=1)); sys.stdout.flush()
json.dump(res, open('rows82_out.json', 'w'), indent=1)
