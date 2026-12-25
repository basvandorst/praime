# gapH59: V(Y) for primes, integers and reals near Y0; block constancy; fraction of primes off the law.
# Object (h36/h57 convention): lower hull of {(a, floor(Y/a)+1) : a in (Y^0.41, sqrt Y]}.
import numpy as np, json, sys, math
from sympy import nextprime

CP = 0.6925  # c' = 2^(1/3) * 2I/pi^2

def hull_V(Y):
    z = Y ** 0.41; A = Y ** 0.5
    a = np.arange(int(math.floor(z)) + 1, int(math.floor(A)) + 1, dtype=np.int64)
    b = (np.floor(Y / a).astype(np.int64) + 1)
    al = a.tolist(); bl = b.tolist()
    hull = []
    for i in range(len(al)):
        px, py = al[i], bl[i]
        while len(hull) >= 2:
            ox, oy = hull[-2]; qx, qy = hull[-1]
            if (qx - ox) * (py - oy) - (qy - oy) * (px - ox) <= 0:
                hull.pop()
            else:
                break
        hull.append((px, py))
    return len(hull)

def law(Y):
    return CP * Y ** (1 / 3) * 0.09 * math.log(Y)

def run(Y0, n, seed=1):
    rng = np.random.default_rng(seed)
    out = {}
    # (i) primes, integers, reals
    ps = []; p = int(Y0)
    while len(ps) < n:
        p = int(nextprime(p)); ps.append(p)
    ints = list(range(int(Y0), int(Y0) + n))
    reals = (Y0 + rng.random(n) * (ps[-1] - Y0)).tolist()
    for name, Ys in (('primes', ps), ('integers', ints), ('reals', reals)):
        V = np.array([hull_V(Y) for Y in Ys], dtype=float)
        L = np.array([law(Y) for Y in Ys])
        out[name] = dict(n=n, Ymin=float(min(Ys)), Ymax=float(max(Ys)), V_mean=float(V.mean()), V_sd=float(V.std()),
                         ratio_mean=float((V / L).mean()), ratio_sd=float((V / L).std()),
                         frac_off_5pct=float((np.abs(V / L - 1) > 0.05).mean()),
                         frac_off_10pct=float((np.abs(V / L - 1) > 0.10).mean()),
                         max_abs_rel_dev=float(np.abs(V / L - 1).max()))
        print(name, json.dumps(out[name]), flush=True)
    # (ii) block constancy: integer Y, Delta = Y^(1/3)/4 integers
    D = int(round(Y0 ** (1 / 3) / 4))
    Ys = (Y0 + rng.random(n // 2) * 0.1 * Y0).astype(np.int64).tolist()
    dV = np.array([hull_V(Y + D) - hull_V(Y) for Y in Ys], dtype=float)
    Vm = out['integers']['V_mean']
    out['block'] = dict(Delta=D, n=len(Ys), max_abs_dV=float(np.abs(dV).max()), sd_dV=float(dV.std()),
                        max_rel=float(np.abs(dV).max() / Vm))
    print('block', json.dumps(out['block']), flush=True)
    json.dump(out, open(f'pvi_{int(Y0)}.json', 'w'), indent=1)

if __name__ == '__main__':
    run(float(sys.argv[1]), int(sys.argv[2]))
