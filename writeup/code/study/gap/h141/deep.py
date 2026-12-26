# gapH141 supplementary (unregistered): share of Q carried by edges with lambda > 40 (outside the direction model of R).
import sys, math, json, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/369893850648/scratchpad/gapH141')
from common import *
CP = 0.692543094
for fn, nuse in (("resid_100000000.json", 600), ("resid_1000000000.json", 300)):
    d = json.load(open(fn)); Ys = d["Ys"][:nuse]; V = np.array(d["V"][:nuse]); R = np.array(d["R"][:nuse])
    Q = (V - V.mean()) - (R - R.mean())
    deep = np.zeros(nuse); wdeep = np.zeros(nuse)
    for it, Y in enumerate(Ys):
        hull, edges = hull_edges(int(Y))
        for (q, p, k, xm) in edges:
            lam = 2 * (q * p) ** 1.5 / math.sqrt(Y + 1)
            if lam > LAMBDA: deep[it] += 1; wdeep[it] += 1 - CP * (lam / 2) ** (1 / 3) * (k - 1)
    c = lambda a, b: float(np.corrcoef(a, b)[0, 1])
    Qd = Q - (wdeep - wdeep.mean())
    print(f"{d['Y0']:.0e}: edges lambda>40 per hull mean {deep.mean():.1f} sd {deep.std(ddof=1):.2f}; their weight sum sd {wdeep.std(ddof=1):.2f}; sd Q {Q.std(ddof=1):.2f}; corr(Q, wdeep) {c(Q, wdeep):+.3f}; sd(Q - wdeep_c) {Qd.std(ddof=1):.2f}; corr(V, deep) {c(V, deep):+.3f}; share of V-variance from deep weights {wdeep.var()/V.var():.3f}")
