import sys, math
from analyze import parse, sigma
from kt import I
from corr import corr
def load_cv(path):
    out = {}
    for line in open(path):
        parts = line.split('|')
        for p in parts[1:]:
            t = p.split()
            if t[0] == 'CV': out[int(parts[0].split()[0])] = [float(x) for x in t[1:]]
    return out
for path in sys.argv[1:]:
    rows = [r for r in parse(path) if r['M'] > 0]
    cvs = load_cv(path)
    D = rows[0]['D']; Phi = 2 ** D - 1
    W = Phi - sum(I(k) for k in range(1, D))
    seen = set(); uniq = []
    for r in rows:
        if r['m'] in seen: continue
        seen.add(r['m']); seen.add(sigma(r['m'])); uniq.append(r)
    idx = {}
    c = 0
    for k in range(D, D + 7):
        for k2 in range(k + 1, D + 8):
            idx[(k, k2)] = c; c += 1
    out = []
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
                    V += 2 * mu0 * cvs[r['m']][idx[(k0, k)]] / k
            rho = V / nu
            preds.append(W * math.exp(nu / (1 - rho) * math.log(rho)))
            obs.append(r['obsE'][n]); stp.append(r['STE'][n])
        out.append(f"j{j}: corr(obs, per-modulus 2nd-moment model) {corr(obs, preds):+.3f}")
    print(D, len(uniq), '; '.join(out))
