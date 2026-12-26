# h200 referee: independent check of Lemma E1 (exceptional set of the one-interval formula is a divisor set).
# Exact integer arithmetic throughout. Own code, not excset.py.
import sys, json, math, time
from sympy import divisor_count, divisors

def hull_vertices(xs, Y):
    # strict vertices of the lower hull of (x, Y//x + 1), x in xs (sorted). pops collinear (cross <= 0).
    pts = [(x, Y//x + 1) for x in xs]
    h = []
    for p in pts:
        while len(h) >= 2:
            (x1,y1),(x2,y2) = h[-2], h[-1]
            cr = (x2-x1)*(p[1]-y1) - (y2-y1)*(p[0]-x1)
            if cr <= 0: h.pop()
            else: break
        h.append(p)
    return set(p[0] for p in h)

def phi(Y, x):
    # Phi(alpha, beta'; gamma) = 1[alpha >= 1 - m_W], W >= K0, all scaled by x^3 (integers).
    r1 = Y % x; r2 = Y % (x*x)
    x3 = x*x*x
    K0 = 1.1447 * x / Y**(1/3)
    W = int(K0) + 2
    best = None
    for k in range(1, W+1):
        t = (k*r2) % (x*x)
        dist = min(t, x*x - t)          # ||k beta'|| * x^2
        val = k*k*Y + x*dist            # (k^2 gamma + ||k beta'||) * x^3
        if best is None or val < best[0]: best = (val, k)
    m_scaled, kstar = best
    alpha_scaled = r1 * x * x           # alpha * x^3
    return (1 if alpha_scaled >= x3 - m_scaled else 0), kstar, (x3 - m_scaled - alpha_scaled)

def run(Y, blocks):
    A = math.isqrt(Y); z = int(round(Y**(1/3)))
    while z**3 > Y: z -= 1
    out = {'Y': Y, 'd': [int(divisor_count(Y-1)), int(divisor_count(Y)), int(divisor_count(Y+1))], 'blocks': []}
    divs = {s: set(divisors(Y+s)) for s in (-1,0,1)}
    for name, X in blocks:
        X = int(X); X2 = min(2*X, A)
        R = int(2.1 * (X2**1.5) / math.sqrt(Y)) + 2
        lo = max(z+1, X - 3*R); hi = min(A, X2 + 3*R)
        xs = list(range(lo, hi+1))
        V = hull_vertices(xs, Y)
        mism = []; sumphi = 0; vtrue = 0
        for x in range(X+1, X2+1):
            L = 1 if x in V else 0
            P, ks, margin = phi(Y, x)
            vtrue += L; sumphi += P
            if L != P:
                K1 = 1.2006 * x / Y**(1/3)
                expl = []
                for k in range(1, int(K1)+1):
                    if (x-k) in divs[0]: expl.append(('Y', -k))
                    if (x-k) in divs[-1]: expl.append(('Y-1', -k))
                    if (x+k) in divs[1]: expl.append(('Y+1', k))
                mism.append({'x': x, 'L': L, 'Phi': P, 'kstar': ks, 'K1': round(K1,2), 'explained': expl})
        K1b = 2.4012 * X * Y**(-1/3)
        bound = K1b * sum(out['d'])
        out['blocks'].append({'eta': name, 'X': X, 'X2': X2, 'V_true': vtrue, 'sumPhi': sumphi,
                              'mismatches': len(mism), 'unexplained': sum(1 for m in mism if not m['explained']),
                              'bound': round(bound,1), 'detail': mism})
        print(Y, name, X, 'V', vtrue, 'sumPhi', sumphi, 'mism', len(mism), 'unexpl', out['blocks'][-1]['unexplained'], 'bound', round(bound,1), flush=True)
    return out

if __name__ == '__main__':
    res = []
    for Y in (10**9, 735134400, 1008000000):
        A = math.isqrt(Y)
        blocks = [('0.02', Y**(1/3+0.02)), ('0.03', Y**(1/3+0.03)), ('0.06', Y**(1/3+0.06)), ('top', A//2)]
        t = time.time(); res.append(run(Y, blocks)); print('time', round(time.time()-t,1))
    json.dump(res, open('/tmp/claude-1000/s/369893850648/scratchpad/gapH200/ref_excset.json','w'), indent=1)
