#!/usr/bin/env python3
"""h196 loops 1208-1209: (A) quadraticity test of the phase at d = n; (B) tilted sums S_2 with an
amplitude in {Y/x^2} and the vertex-analogue hit count, sampled and (small cases) all Y."""
import sys, json, math, time, random, itertools
import numpy as np

def polydivmod(a, b, p):
    """a, b coefficient lists (index = degree), b monic. returns (q, r) with deg r < deg b."""
    a = a[:]
    db = len(b) - 1
    q = [0] * max(1, len(a) - db)
    for i in range(len(a) - 1, db - 1, -1):
        c = a[i] % p
        if c:
            q[i - db] = c
            for j in range(db + 1):
                a[i - db + j] = (a[i - db + j] - c * b[j]) % p
    return q, [v % p for v in a[:db]] if db > 0 else []

def polymul(a, b, p):
    r = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                r[i + j] = (r[i + j] + ai * bj) % p
    return r

def monics(p, d):
    for c in itertools.product(range(p), repeat=d):
        yield list(c) + [1]

def top(r, d, k):
    """coefficient of t^(d-1-k) of r (deg r < d), 0 if absent"""
    i = d - 1 - k
    return r[i] if 0 <= i < len(r) else 0

def e(c, p):
    return np.exp(2j * np.pi * c / p)

# ---------- (A) quadraticity of theta(x) = coeff_{t^-1}(Y/x) as a function of x at d = n ----------
def phase_table(p, n2, d, Y):
    tab = {}
    for x in monics(p, d):
        q, r = polydivmod(Y, x, p)
        tab[tuple(x[:-1])] = top(r, d, 0)
    return tab

def third_difference_test(p, n2, d, Y, trials=300, seed=1):
    rng = random.Random(seed)
    tab = phase_table(p, n2, d, Y)
    keys = list(tab)
    bad = 0
    for _ in range(trials):
        x = rng.choice(keys)
        u, v, w = (tuple(rng.randrange(p) for _ in range(d)) for _ in range(3))
        add = lambda *vs: tuple(sum(c) % p for c in zip(*vs))
        # D_u D_v D_w f (x) = sum over subsets
        s = 0
        for su in (0, 1):
            for sv in (0, 1):
                for sw in (0, 1):
                    pt = x
                    if su: pt = add(pt, u)
                    if sv: pt = add(pt, v)
                    if sw: pt = add(pt, w)
                    s += (-1) ** (su + sv + sw) * tab[pt]
        if s % p:
            bad += 1
    return bad

# ---------- (B) tilted sums ----------
def tilted(p, n2, d, Ys, seed=7):
    rng = np.random.default_rng(seed)
    Grand = e(rng.integers(0, p, size=(p, p)), p)       # random unimodular amplitude of the top two tilt coeffs
    xs = list(monics(p, d))
    x2s = [polymul(x, x, p) for x in xs]
    out = dict(S1=[], S2ind=[], S2rand=[], Hit=[], Hitmean=None)
    # expected hit count: r_1 uniform -> P(z leading zeros) ; window q^-(1+z), z = min(2, zeros)
    pz = [(1 - 1 / p), (1 - 1 / p) / p, 1 / p ** 2]      # z = 0, 1, >=2
    out['Hitmean'] = p ** d * sum(pz[z] / p ** (1 + z) for z in range(3))
    for Y in Ys:
        s1 = s2i = s2r = 0j
        hit = 0
        for x, x2 in zip(xs, x2s):
            _, r2 = polydivmod(Y, x2, p)               # Y mod x^2, deg < 2d
            r1, r0 = polydivmod(r2, x, p)              # r2 = r1 x + r0
            c0 = top(r0, d, 0)                          # fast coordinate: top coeff of {Y/x}
            a = top(r1, d, 0); b = top(r1, d, 1)        # slow coordinate: top two coeffs of {Y/x^2}-ish
            ph = e(c0, p)
            s1 += ph
            s2i += ph * (a == 0)
            s2r += ph * Grand[a, b]
            z = 0 if a else (1 if b else 2)
            # hit: deg r0 <= d-2-z  <=> top z+1 coefficients of r0 vanish
            if all(top(r0, d, k) == 0 for k in range(z + 1)):
                hit += 1
        out['S1'].append(abs(s1)); out['S2ind'].append(abs(s2i)); out['S2rand'].append(abs(s2r)); out['Hit'].append(hit)
    return out

def summarize(p, d, res, nY):
    sq = math.sqrt(p ** d)
    g = math.sqrt(math.log(nY))
    rows = {}
    for key, norm in (('S1', 1.0), ('S2ind', math.sqrt(1 / p)), ('S2rand', 1.0)):
        a = np.array(res[key]) / (sq * norm)
        rows[key] = dict(rms=float(np.sqrt((a ** 2).mean())), max=float(a.max()), gauss_extreme=g)
    h = np.array(res['Hit'], dtype=float)
    mu = res['Hitmean']
    rows['Hit'] = dict(mean_expected=mu, mean=float(h.mean()), sd_over_sqrtmean=float(h.std() / math.sqrt(mu)),
                       maxdev_over_sqrtmean=float(np.abs(h - mu).max() / math.sqrt(mu)), maxdev_over_mean=float(np.abs(h - mu).max() / mu),
                       gauss_extreme=math.sqrt(2 * math.log(nY)))
    return rows

if __name__ == '__main__':
    t0 = time.time()
    results = {}
    # (A)
    for p, n2 in [(3, 8), (3, 10), (5, 6), (5, 8), (2, 10), (2, 12)]:
        n = n2 // 2
        rng = random.Random(11)
        bad_tot = 0
        for _ in range(3):
            Y = [rng.randrange(p) for _ in range(n2)] + [1]
            bad_tot += third_difference_test(p, n2, n, Y)
        results[f'A_p{p}_2n{n2}'] = bad_tot
        print(f"(A) p={p} 2n={n2} d=n={n}: nonzero third differences of the phase: {bad_tot} / 900", flush=True)
    # also at d = n-1 for comparison
    for p, n2 in [(3, 8), (5, 8)]:
        n = n2 // 2
        rng = random.Random(12)
        Y = [rng.randrange(p) for _ in range(n2)] + [1]
        bad = third_difference_test(p, n2, n - 1, Y)
        results[f'A_p{p}_2n{n2}_dnm1'] = bad
        print(f"(A) p={p} 2n={n2} d=n-1={n-1}: nonzero third differences: {bad} / 300", flush=True)
    # (B) all Y small cases
    for p, n2, d in [(2, 10, 5), (3, 8, 4), (3, 8, 3)]:
        Ys = [list(c) + [1] for c in itertools.product(range(p), repeat=n2)]
        res = tilted(p, n2, d, Ys)
        rows = summarize(p, d, res, len(Ys))
        results[f'B_all_p{p}_2n{n2}_d{d}'] = rows
        print(f"(B all Y, {len(Ys)}) p={p} 2n={n2} d={d}:", json.dumps(rows), f"{time.time()-t0:.0f}s", flush=True)
    # (B) sampled
    rng = random.Random(5)
    for p, n2, d, nY in [(3, 12, 6, 300), (3, 12, 5, 300), (3, 12, 4, 300), (5, 8, 4, 300), (5, 8, 3, 300), (3, 14, 7, 150), (3, 14, 6, 150), (5, 10, 5, 100), (5, 10, 4, 100)]:
        Ys = [[rng.randrange(p) for _ in range(n2)] + [1] for _ in range(nY)]
        res = tilted(p, n2, d, Ys)
        rows = summarize(p, d, res, nY)
        results[f'B_sample_p{p}_2n{n2}_d{d}'] = rows
        print(f"(B sample {nY}) p={p} 2n={n2} d={d}:", json.dumps(rows), f"{time.time()-t0:.0f}s", flush=True)
    json.dump(results, open('tilt.json', 'w'), indent=1)
