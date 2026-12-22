"""Round 193 (preregister/round193.txt): third cumulants of residue-class block counts in the character basis at 1e12,
against the exact Hardy-Littlewood third cumulant (pair + triple singular series, classes resolved), and against the
pair-correlation-only alternative (A0). usage: python3 r193.py  (env R193_H, R193_L0, R193_L1, R193_OUT)"""
import os, json, math, time, cmath, itertools
import numpy as np
from sympy import primitive_root
import common as C, r47, theory2 as T2

OUT = r47.OUT; PATH = os.path.join(OUT, os.environ.get('R193_OUT', 'r193.json'))
L0 = int(float(os.environ.get('R193_L0', 1.04e12))); L1 = int(float(os.environ.get('R193_L1', 1.041e12)))
H = int(os.environ.get('R193_H', 1000)); QS = (3, 5, 7); NCHUNK = 200


def characters(q):
    units = [a for a in range(1, q) if math.gcd(a, q) == 1]; g = int(primitive_root(q)); dl = {}; x = 1
    for j in range(len(units)):
        dl[x] = j; x = x * g % q
    return units, [{u: cmath.exp(2j * math.pi * t * dl[u] / len(units)) for u in units} for t in range(len(units))]


def tables(Hmax):
    d = np.arange(1, Hmax); S2 = np.zeros(Hmax); S2[1:] = T2.S_many(np.stack([np.zeros_like(d), d], 1), P=Hmax)
    U = []; Vv = []; S3 = []
    for v in range(2, Hmax):
        u = np.arange(1, v); rows = np.stack([np.zeros_like(u), u, np.full_like(u, v)], 1)
        S3.append(T2.S_many(rows, P=Hmax)); U.append(u); Vv.append(np.full_like(u, v))
    return S2, np.concatenate(U), np.concatenate(Vv), np.concatenate(S3)


def model(q, S2, U, Vv, S3, lam, h):
    """exact HL third cumulants in the character basis: dict (c1,c2,c3) -> (kappa3, kappa3 without the connected triple part)."""
    units, chars = characters(q); phi = len(units); n = len(chars); us = set(units)
    N2 = {w: sum(1 for a in units if (a + w) % q in us) for w in range(q)}
    prod = {}                                                     # index of the product character
    for i in range(n):
        for j in range(n):
            vals = {u: chars[i][u] * chars[j][u] for u in units}
            prod[(i, j)] = next(k for k in range(n) if all(abs(chars[k][u] - vals[u]) < 1e-9 for u in units))
    uu = np.arange(1, h); S2h = S2[1:h]
    Pair = {}
    for i in range(n):
        for j in range(n):
            coef = np.array([sum(np.conj(chars[i][a]) * np.conj(chars[j][(a + w) % q]) + np.conj(chars[i][(a + w) % q]) * np.conj(chars[j][a])
                                 for a in units if (a + w) % q in us) / N2[w] for w in range(q)])
            Pair[(i, j)] = complex(np.sum((h - uu) * S2h * coef[uu % q]))
    m = Vv < h; U_, V_, S3_ = U[m], Vv[m], S3[m]; um = U_ % q; vm = V_ % q
    out = {}
    for c in itertools.product(range(n), repeat=3):
        chi = [chars[i] for i in c]
        def w(a, b, cc):
            return sum(np.conj(chi[0][x]) * np.conj(chi[1][y]) * np.conj(chi[2][z]) for (x, y, z) in itertools.permutations((a, b, cc)))
        cA = np.zeros((q, q), complex)
        for a1 in range(q):
            for a2 in range(q):
                adm = [a for a in units if (a + a1) % q in us and (a + a2) % q in us]
                if adm:
                    cA[a1, a2] = sum(w(a, (a + a1) % q, (a + a2) % q) for a in adm) / len(adm)
        Triple = complex(np.sum((h - V_) * S3_ * cA[um, vm]))
        c1, c2, c3 = c; p12 = prod[(c1, c2)]; p13 = prod[(c1, c3)]; p23 = prod[(c2, c3)]; prodp = prod[(p12, c3)] == 0; allp = c == (0, 0, 0)
        E1 = h / lam
        # E3 in characters: Triple/lam^3 + Pair^{(chi1chi2),chi3}/lam^2 + Pair^{(chi1chi3),chi2}/lam^2 + Pair^{chi1,(chi2chi3)}/lam^2 + [all principal] h/lam
        E3 = Triple / lam ** 3 + (Pair[(p12, c3)] + Pair[(p13, c2)] + Pair[(c1, p23)]) / lam ** 2 + (E1 if prodp else 0)
        # subtractions: delta_{chi3=1} (h/lam)[Pair^{chi1chi2}/lam^2 + delta_{chi1chi2=1} h/lam] + perms; + 2 (h/lam)^3 [all principal]
        sub = 0
        if c3 == 0: sub += E1 * (Pair[(c1, c2)] / lam ** 2 + (E1 if p12 == 0 else 0))
        if c2 == 0: sub += E1 * (Pair[(c1, c3)] / lam ** 2 + (E1 if p13 == 0 else 0))
        if c1 == 0: sub += E1 * (Pair[(c2, c3)] / lam ** 2 + (E1 if p23 == 0 else 0))
        k3 = E3 - sub + (2 * E1 ** 3 if allp else 0)
        # connected triple part R_c = Triple - h [delta_{chi3=1} Pair^{chi1chi2} + ...] + 2h^3 [all principal]; A0 = k3 - R_c/lam^3
        Rc = Triple - h * ((Pair[(c1, c2)] if c3 == 0 else 0) + (Pair[(c1, c3)] if c2 == 0 else 0) + (Pair[(c2, c3)] if c1 == 0 else 0)) + (2 * h ** 3 if allp else 0)
        out[c] = (k3, k3 - Rc / lam ** 3, Rc, prodp)
    return chars, out


def data(q):
    units, chars = characters(q); n = len(chars); X = [[] for _ in range(n)]
    for s in range(L0, L1, 10 ** 8):
        W = min(10 ** 8, L1 - s); W -= W % H
        P = np.nonzero(C.primes_mask(s, W))[0].astype(np.int64) + s; blk = (P - s) // H
        cnt = {a: np.bincount(blk[P % q == a], minlength=W // H).astype(np.float64) for a in units}
        for i in range(n):
            X[i].append(sum(np.conj(chars[i][a]) * cnt[a] for a in units))
    X = [np.concatenate(x) for x in X]; X = [x - x.mean() for x in X]
    return X


def cumulants(X, triples):
    M = len(X[0]); res = {}
    for c in triples:
        prodv = X[c[0]] * X[c[1]] * X[c[2]]
        k = prodv.mean()                                        # centred third moment = third cumulant
        ch = np.array_split(prodv, NCHUNK); means = np.array([x.mean() for x in ch]); pseudo = (NCHUNK * k - (NCHUNK - 1) * means) / 1
        jk = np.array([(prodv.sum() - x.sum()) / (M - len(x)) for x in ch]); se = math.sqrt((NCHUNK - 1) / NCHUNK * np.sum(np.abs(jk - jk.mean()) ** 2))
        res[c] = (complex(k), se)
    return res


if __name__ == '__main__':
    t0 = time.time(); lam = float(np.mean(np.log(np.linspace(L0, L1, 1001))))
    S2, U, Vv, S3 = tables(H + 1); print('tables %d s' % (time.time() - t0), flush=True)
    res = {'lambda': lam, 'L0': L0, 'L1': L1, 'H': H}
    # total count: q = 1 handled as q = 3 principal triple (X_1 = N)
    for q in QS:
        chars, mod = model(q, S2, U, Vv, S3, lam, H); X = data(q); n = len(chars)
        triples = list(itertools.product(range(n), repeat=3)); cum = cumulants(X, triples)
        rows = []
        for c in triples:
            k3, a0, Rc, allp = mod[c]; k, se = cum[c]
            rows.append({'triple': list(c), 'principal_product': bool(allp), 'pred': [k3.real, k3.imag], 'A0': [a0.real, a0.imag], 'Rc': [Rc.real, Rc.imag],
                         'data': [k.real, k.imag], 'se': se, 'z_pred': (k.real - k3.real) / se, 'z_A0': (k.real - a0.real) / se, 'z_imag': k.imag / se})
        res['q%d' % q] = {'q': q, 'blocks': len(X[0]), 'rows': rows}
        for r in rows:
            if r['principal_product']:
                print('q=%d triple %s: data %+.4f (se %.4f)  pred %+.4f (z %+.2f)  A0 %+.4f (z %+.2f)  Rc/lam^3 %+.4f  imag data %+.4f pred %+.4f' %
                      (q, r['triple'], r['data'][0], r['se'], r['pred'][0], r['z_pred'], r['A0'][0], r['z_A0'], r['Rc'][0] / lam ** 3, r['data'][1], r['pred'][1]), flush=True)
        nz = [r for r in rows if not r['principal_product']]
        exc = sum(1 for r in nz if abs(r['data'][0]) > 3 * r['se'] or abs(r['data'][1]) > 3 * r['se'])
        res['q%d' % q]['nonprincipal_triples'] = len(nz); res['q%d' % q]['nonprincipal_exceedances'] = exc
        print('q=%d: %d triples with non-principal product, %d with |kappa3| > 3 SE; %d s' % (q, len(nz), exc, time.time() - t0), flush=True)
    tot = next(r for r in res['q3']['rows'] if r['triple'] == [0, 0, 0])
    res['R1_pass'] = bool(abs(tot['z_pred']) <= 3 and abs(tot['z_A0']) > 3)
    r3 = [r for r in res['q3']['rows'] if r['triple'] == [0, 1, 1]]
    r5 = [r for r in res['q5']['rows'] if r['triple'] in ([0, 1, 3], [1, 1, 2])]
    sel = r3 + r5
    res['R2_pass'] = bool(all(abs(r['z_pred']) <= 3 for r in sel) and sum(1 for r in sel if abs(r['z_A0']) > 3) >= 2)
    print('R1 %s R2 %s' % (res['R1_pass'], res['R2_pass']))
    res['seconds'] = time.time() - t0; json.dump(res, open(PATH, 'w'), indent=1); print('written', PATH)
