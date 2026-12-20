import math, sys
from collections import defaultdict
exec(open("pairs.py").read())
sys.argv = ["x"]
exec(open("../k_zeros/kpred.py").read().replace('if __name__ == "__main__":', 'if False:'))

TOL_REG = Dc("1e-13")


def is_rat(e, q, amended):
    if e < TOL_REG:
        return True
    return amended and q <= 30 and e < Dc("1e-9")


mods = load("chars9.txt")
for amended in (False, True):
    groups = defaultdict(float)
    mean_double = 0.0
    galois_fail = galois_tot = 0
    by_order = defaultdict(lambda: [0, 0])
    dens = defaultdict(int)
    for m in mods:
        Nf = m["Nf"]
        w = 1.0
        phi = 1
        for N in Nf:
            w /= N - 1
            phi *= N
        a = 2 * w / phi
        sig = {}
        for c, (o, th) in m["chars"].items():
            rl = []
            for ph in pairs(th):
                f = min(ph, 1 - ph)
                if f < Dc("1e-7"):
                    mean_double += a
                    continue
                e, p, q = best(ph)
                if is_rat(e, q, amended):
                    key = ("r", Fraction(min(p, q - p), q))
                    rl.append(q)
                    dens[q] += 1
                else:
                    key = ("i", round(float(f), 9))
                groups[key] += a
            sig[c] = sorted(rl)
            by_order[o][0] += 1
            by_order[o][1] += 1 if rl else 0
        for c, (o, th) in m["chars"].items():
            ex, t = [], c
            for N in Nf:
                ex.append(t % N)
                t //= N
            for aa in range(2, o):
                if math.gcd(aa, o) != 1:
                    continue
                cc, mul = 0, 1
                for e_, N in zip(ex, Nf):
                    cc += (e_ * aa % N) * mul
                    mul *= N
                galois_tot += 1
                if sig[cc] != sig[c]:
                    galois_fail += 1
    var_r = sum((A * A if k[1] == Fraction(1, 2) else A * A / 2) for k, A in groups.items() if k[0] == "r")
    var_i = sum(A * A / 2 for k, A in groups.items() if k[0] == "i")
    L = 1
    for k in groups:
        if k[0] == "r":
            L = L * k[1].denominator // math.gcd(L, k[1].denominator)
    print("amended" if amended else "registered", "criterion")
    print("  rational pairs by denominator:", dict(sorted(dens.items())))
    print("  Galois closure failures: %d of %d checks" % (galois_fail, galois_tot))
    print("  var share rational: %.4f  (var_r %.3e var_i %.3e)  period L = %d" % (var_r / (var_r + var_i), var_r, var_i, L))
    print("  distinct rational freqs %d, irrational groups %d, double-zero mean weight %.3e" % (sum(1 for k in groups if k[0] == "r"), sum(1 for k in groups if k[0] == "i"), mean_double))
    print("  orders with rational pairs:", {o: v for o, v in sorted(by_order.items()) if v[1]})
    if amended:
        G = groups

nmin, nmax = 28, 120
W, X = build(nmax)
recon = {}
for n in range(nmin, nmax + 1):
    m_ = n - 2
    I = irr(n)
    sumS2 = S0 * S0 * sum(X[k] * (2 ** (m_ - k) - 1) for k in range(m_))
    C = float(Dc(2 ** (2 * n)) * S0 / (Dc(I * I) * sumS2) * Dc(2 ** n) / Dc(n * n))
    recon[n] = (C * sum(A * math.cos(2 * math.pi * n * float(k[1])) for k, A in G.items()),
                C * sum(A * math.cos(2 * math.pi * n * float(k[1])) for k, A in G.items() if k[0] == "r"))
rows = {int(l.split()[0]): [float(x) for x in l.split()[1:]] for l in open("../k_zeros/pred_14_120.txt")}
obs = [sum(rows[n][1 + k] for k in range(4, 10)) for n in range(nmin, nmax + 1)]
rec = [recon[n][0] for n in range(nmin, nmax + 1)]
mo, mr = sum(obs) / len(obs), sum(rec) / len(rec)
co = sum((x - mo) * (y - mr) for x, y in zip(obs, rec)) / math.sqrt(sum((x - mo) ** 2 for x in obs) * sum((y - mr) ** 2 for y in rec))
rd = math.sqrt(sum(((x - mo) - (y - mr)) ** 2 for x, y in zip(obs, rec)) / len(obs))
print("V1: corr %.5f  rms diff %.5f  rms obs %.4f" % (co, rd, math.sqrt(sum((x - mo) ** 2 for x in obs) / len(obs))))
P = [recon[n][1] for n in range(nmin, nmax + 1)]
mp = sum(P) / len(P)
print("rational part over n=28..120: rms %.4f" % math.sqrt(sum((x - mp) ** 2 for x in P) / len(P)))
with open("recon.txt", "w") as fo:
    for i, n in enumerate(range(nmin, nmax + 1)):
        fo.write("%d %.6f %.6f %.6f\n" % (n, obs[i] - mo, rec[i] - mr, P[i] - mp))
