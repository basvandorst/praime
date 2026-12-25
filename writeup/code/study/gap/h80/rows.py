"""Row-tail share of the locator's hull cost at 1e12 (and 1e9, 1e14), from `winpar nextlog p`.
Each DH line: N eseg eunit ops evert for one D_half(N) call.  The row s of a call is
recovered from s = round(sqrt(p/N)) (N = floor((p+a)/s^2), a <= gap << p).
Also checks the trivial bound B <= sqrt N + N/z + 2 and the Andrews-type ratio V^3/(N ln(A/z)).
"""
import subprocess, sys, random, math, json
from collections import defaultdict
random.seed(80)
out = {}
for X, nstart in [(10**9, 40), (10**12, 40), (10**14, 12)]:
    tot = defaultdict(lambda: [0, 0, 0])   # per s-class: [calls, evert, eseg]
    big = 0; maxratio_B = 0; maxratio_A = 0; nq = 0
    for _ in range(nstart):
        p = X + random.randrange(int(X**0.6))
        r = subprocess.run(['./winpar', 'nextlog', str(p)], capture_output=True, text=True).stdout
        for line in r.splitlines():
            if line.startswith('DH '):
                f = line.split(); N = int(f[1]); eseg = int(f[2]); ops = int(f[4]); evert = int(f[5])
                s = round(math.sqrt(p / N)) if N > 0 else 0
                cls = 's<=8' if s <= 8 else ('8<s<=100' if s <= 100 else 's>100')
                tot[cls][0] += 1; tot[cls][1] += evert; tot[cls][2] += eseg
                if N > 1000:
                    z = 2 * (2 * N) ** (1 / 3) + 1; A = math.sqrt(N)
                    maxratio_B = max(maxratio_B, eseg / (A + N / z + 2))
                    if A > z:
                        maxratio_A = max(maxratio_A, evert ** 3 / (N * math.log(A / z)))
            elif line.startswith('NEXT '):
                nq += int(line.split('queries=')[1].split()[0])
    V = sum(v[1] for v in tot.values()); E = sum(v[2] for v in tot.values())
    out[str(X)] = {k: {'calls': v[0], 'evert_share': v[1] / V, 'eseg_share': v[2] / E} for k, v in tot.items()}
    out[str(X)]['queries'] = nq
    out[str(X)]['max B/(sqrtN+N/z+2)'] = maxratio_B
    out[str(X)]['max V^3/(N ln(A/z))'] = maxratio_A
    print(X, json.dumps(out[str(X)], indent=1))
json.dump(out, open('rows_out.json', 'w'), indent=1)
