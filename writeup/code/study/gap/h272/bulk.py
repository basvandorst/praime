"""h272: the bulk-repair hatch. Exact integers/rationals for every count and identity."""
import json, math, random, sys
from fractions import Fraction
import numpy as np

def piece(Y, x0):
    l = round((x0**4 / Y) ** (1/3))
    D = x0**3
    r = [ (Y*(x0*x0 - x0*t + t*t)) % D for t in range(l) ]
    return l, D, r

def split(r, D, M):
    """S_minus: r/D < 1/M  <=>  M*r < D.   S_plus: r/D > 1-1/M  <=>  M*(D-r) < D."""
    sm = [i for i, v in enumerate(r) if M*v < D]
    sp = [i for i, v in enumerate(r) if M*(D - v) < D]
    return sm, sp

def check_identity(r, D, M):
    sm, sp = split(r, D, M)
    S = sorted(set(sm) | set(sp))
    R = sum((Fraction(r[t], D) - Fraction(1,2)) for t in S)
    delta = len(sp) - len(sm)
    E = sum(Fraction(r[t], D) for t in sm) - sum(1 - Fraction(r[t], D) for t in sp)
    ok_id = (R == Fraction(delta, 2) + E)
    ok_bd = abs(E) <= Fraction(len(S), M)
    return dict(M=M, nS=len(S), nsm=len(sm), nsp=len(sp), delta=delta,
                E=float(E), absE=float(abs(E)), bound=float(Fraction(len(S), M)),
                ok_id=ok_id, ok_bd=ok_bd), S

def fourier(S, l, rnd):
    if len(S) < 2: return None, None
    t = np.array(S, dtype=np.float64)
    k = np.arange(1, l, dtype=np.float64)
    # |sum_t e(kt/l)| for all k, O(l*|S|)
    ang = 2*np.pi*np.outer(k, t)/l
    F = np.abs(np.cos(ang).sum(1) + 1j*np.sin(ang).sum(1)).max()/len(S)
    Sr = rnd.sample(range(l), len(S))
    tr = np.array(Sr, dtype=np.float64)
    angr = 2*np.pi*np.outer(k, tr)/l
    Fr = np.abs(np.cos(angr).sum(1) + 1j*np.sin(angr).sum(1)).max()/len(S)
    return F, Fr

def chi2p(S, l, nb=10):
    if len(S) < 10: return None
    obs = np.zeros(nb)
    for t in S: obs[min(nb-1, t*nb//l)] += 1
    exp = len(S)/nb
    c = float(((obs-exp)**2/exp).sum())
    from scipy.stats import chi2
    return float(chi2.sf(c, nb-1))

def runs(S):
    if not S: return 0
    n = 1
    for a, b in zip(S, S[1:]):
        if b != a+1: n += 1
    return n

def run(Y, npieces, seed, label, mult=(1,2,4), heldout=False):
    rnd = random.Random(seed)
    A = math.isqrt(Y)
    out = []
    for _ in range(npieces):
        x0 = rnd.randrange(A, 2*A)
        l, D, r = piece(Y, x0)
        if l < 20: continue
        Ms = sorted({max(2, round(m*math.sqrt(l))) for m in mult} | {max(2, l//5)})
        rec = dict(Y=Y, x0=x0, l=l, rows=[])
        for M in Ms:
            d, S = check_identity(r, D, M)
            if M == Ms[-2] or (len(Ms) < 2):
                pass
            d['runs'] = runs(S); d['nmax'] = len(S)
            if len(S) >= 10 and l <= 30000:
                F, Fr = fourier(S, l, rnd)
                d['F'], d['Frand'] = F, Fr
                d['chi2p'] = chi2p(S, l)
            rec['rows'].append(d)
        out.append(rec)
    json.dump(out, open(f'bulk_{label}.json','w'))
    return out

def summarise(out, label, sqrt_mult=4):
    rows = [d for rec in out for d in rec['rows']]
    nid = sum(1 for d in rows if not d['ok_id']); nbd = sum(1 for d in rows if not d['ok_bd'])
    print(f"[{label}] pieces {len(out)}  (piece,M) pairs {len(rows)}"
          f"  identity failures {nid}  bound failures {nbd}")
    # P2: M >= 4 sqrt(l)
    big = [(rec,d) for rec in out for d in rec['rows'] if d['M'] >= sqrt_mult*math.sqrt(rec['l'])]
    if big:
        frac = sum(1 for _, d in big if d['absE'] < 0.5)/len(big)
        print(f"   P2: |E|<1/2 in {frac:.4f} of {len(big)} pairs with M>=4sqrt(l)"
              f"   median |E| {np.median([d['absE'] for _,d in big]):.4g}")
    Fs = [(d['F'], d['Frand']) for d in rows if d.get('F')]
    if Fs:
        rat = [a/b for a, b in Fs]
        print(f"   P3: F(S)/F(rand) median {np.median(rat):.4f}  "
              f"[{min(rat):.3f},{max(rat):.3f}]  n={len(rat)}")
    ps = [d['chi2p'] for d in rows if d.get('chi2p') is not None]
    if ps: print(f"   P3b: chi2 p>0.05 in {sum(1 for p in ps if p>0.05)/len(ps):.4f} of {len(ps)}"
                 f"  median p {np.median(ps):.4f}")
    rr = [d['runs']/d['nmax'] for d in rows if d['nmax'] >= 10]
    if rr: print(f"   P4: runs/|S| median {np.median(rr):.4f}  min {min(rr):.4f}")
    dd = [(abs(d['delta'])/math.sqrt(d['nS']), d['delta']) for d in rows if d['nS'] >= 10]
    if dd:
        print(f"   P5: median |Delta|/sqrt|S| {np.median([a for a,_ in dd]):.4f}"
              f"   frac Delta>0 {sum(1 for _,b in dd if b>0)/len(dd):.4f}  n={len(dd)}")

if __name__ == '__main__':
    which = sys.argv[1]
    if which == 'main':
        for Y, n, sd, lab in ((10**8, 40, 11, '1e8'), (10**10, 24, 12, '1e10')):
            summarise(run(Y, n, sd, lab), lab)
        rnd = random.Random(777)
        Yr = rnd.randrange(10**10, 2*10**10)
        print("random Y =", Yr)
        summarise(run(Yr, 24, 13, 'randY'), 'randY')
    elif which == 'heldout':
        rnd = random.Random(31337)
        Yr = rnd.randrange(10**13, 2*10**13)
        print("held-out random Y =", Yr)
        summarise(run(Yr, 6, 14, 'heldout'), 'heldout')
