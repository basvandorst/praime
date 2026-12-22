"""Round 193 (theory): connected triple sums of the Hardy-Littlewood class densities in the character basis, R^{chi1 chi2 chi3}(h), for q = 3 and 5, and the total R_3(h) check, from the exact S_3 table to V (usage: python3 r193_triples.py 4000; V >= 2000 writes the log to the scratchpad path below). Numbers quoted in consec/THIRDORDER_22DEC.md."""
import numpy as np, math, time, sys, cmath, itertools
import theory2 as T2
V = int(sys.argv[1]); t0 = time.time()
d = np.arange(1, V); S2 = np.zeros(V); S2[1:] = T2.S_many(np.stack([np.zeros_like(d), d], 1), P=V)
# flat table: index of (u,v) -> S3
U = []; Vv = []; S3 = []
for v0 in range(2, V, 100):
    rows = []
    for v in range(v0, min(v0 + 100, V)):
        u = np.arange(1, v); rows.append(np.stack([np.zeros_like(u), u, np.full_like(u, v)], 1))
    rows = np.concatenate(rows); S3.append(T2.S_many(rows, P=V)); U.append(rows[:, 1]); Vv.append(rows[:, 2])
U = np.concatenate(U); Vv = np.concatenate(Vv); S3 = np.concatenate(S3)
print('table %d rows, %d s' % (len(S3), time.time() - t0), flush=True)
np.savez('/tmp/claude-1000/s/547778661442/scratchpad/s3table_%d.npz' % V, U=U, V=Vv, S3=S3, S2=S2)
gam = 0.5772156649015329


def character_table(q):
    units = [a for a in range(1, q) if math.gcd(a, q) == 1]
    from sympy import primitive_root
    g = int(primitive_root(q)); dl = {}; x = 1
    for j in range(len(units)):
        dl[x] = j; x = x * g % q
    chars = [{u: cmath.exp(2j * math.pi * t * dl[u] / len(units)) for u in units} for t in range(len(units))]
    return units, chars


def connected_triple_sums(q, hs):
    """R^{chi1 chi2 chi3}(h) = sum_{abc} conj chi1(a) chi2(b) chi3(c) T_c^{abc}(h), with
    T_c^{abc} = Triple^{abc} - (h/phi)(Pair^{ab} + Pair^{ac} + Pair^{bc}) + 2 h^3/phi^3  (the lam^-3 part of the third cumulant
    of the class counts), Triple = sum over ordered offsets (u,v) matching the classes of (h - span) S3/N3, Pair^{ab} = sum over
    offsets u = b - a of (h - |u|) S(u)/N2(u)."""
    units, chars = character_table(q); phi = len(units); nchi = len(chars); us = set(units)
    N2t = {w: sum(1 for a in units if (a + w) % q in us) for w in range(q)}
    um = U % q; vm = Vv % q; hs_arr = np.array(hs, float); res = {}
    # pair sums in the character basis
    uu = np.arange(1, V); cumS = {}
    Pair = {}
    for c1 in range(nchi):
        for c2 in range(nchi):
            coef = np.zeros(q, complex)
            for w_ in range(q):
                coef[w_] = sum(np.conj(chars[c1][a]) * np.conj(chars[c2][(a + w_) % q]) + np.conj(chars[c1][(a + w_) % q]) * np.conj(chars[c2][a])
                               for a in units if (a + w_) % q in us) / N2t[w_]
            f = S2[1:] * coef[uu % q]; cf = np.cumsum(f); cuf = np.cumsum(uu * f)
            Pair[(c1, c2)] = np.array([h * cf[int(h) - 2] - cuf[int(h) - 2] for h in hs_arr])   # sum_{u<h} (h-u) f(u)
    for c in itertools.product(range(nchi), repeat=3):
        chi = [chars[i] for i in c]
        def w(a, b, cc):
            return sum(np.conj(chi[0][x]) * np.conj(chi[1][y]) * np.conj(chi[2][z]) for (x, y, z) in itertools.permutations((a, b, cc)))
        cA = np.zeros((q, q), complex)
        for umv in range(q):
            for vmv in range(q):
                adm = [a for a in units if (a + umv) % q in us and (a + vmv) % q in us]
                if adm:
                    cA[umv, vmv] = sum(w(a, (a + umv) % q, (a + vmv) % q) for a in adm) / len(adm)
        val = S3 * cA[um, vm]
        G = np.bincount(Vv, weights=val.real, minlength=V) + 1j * np.bincount(Vv, weights=val.imag, minlength=V)
        cG = np.cumsum(G); cvG = np.cumsum(np.arange(V) * G)
        Triple = np.array([h * cG[int(h) - 1] - cvG[int(h) - 1] for h in hs_arr])
        R = Triple.copy()
        if c[2] == 0: R -= hs_arr * Pair[(c[0], c[1])]
        if c[1] == 0: R -= hs_arr * Pair[(c[0], c[2])]
        if c[0] == 0: R -= hs_arr * Pair[(c[1], c[2])]
        if c == (0, 0, 0): R += 2 * hs_arr ** 3
        res[c] = R
    return chars, res


hs = list(range(200, V + 1, 100))
import sys as _s
if V >= 2000:
    _s.stdout = open("/tmp/claude-1000/s/547778661442/scratchpad/r3class_%d.log" % V, "w")
# total R_3 check against the direct formula
cumS = np.cumsum(S2); cumdS = np.cumsum(np.arange(V) * S2)
G0 = np.bincount(Vv, weights=S3, minlength=V); cA = np.cumsum(G0); cvA = np.cumsum(np.arange(V) * G0)
for q in (3, 5):
    chars, res = connected_triple_sums(q, hs)
    print('q = %d:' % q)
    for c, arr in res.items():
        if np.max(np.abs(arr)) < 1e-6 * max(1, np.max(np.abs(res[(0, 0, 0)]))):
            continue
        a = arr / (np.array(hs) * np.log(hs) ** 2)
        print('  chi-triple %s (orders %s): R/(h ln^2 h) at h = %s: %s' % (c, [round(abs(np.angle(chars[i][[u for u in chars[i]][1]])) / (2 * math.pi), 3) for i in c], hs[::len(hs) // 5], np.round(a[::len(hs) // 5].real, 4)))
    if q == 3:
        h = np.array(hs, float); T3 = h * cA[np.array(hs) - 1] - cvA[np.array(hs) - 1]; P2 = h * cumS[np.array(hs) - 1] - cumdS[np.array(hs) - 1]
        R3 = 6 * T3 - 6 * (h - 2) * P2 + 2 * h * (h - 1) * (h - 2)
        gam=0.5772156649015329; B=1-gam-math.log(2*math.pi)
        print('  check: (6T3 - 6hP2 + 2h^3)/(h ln^2 h):', np.round(((6*T3-6*h*P2+2*h**3) / (h * np.log(h) ** 2))[::len(hs) // 5], 4), ' character (0,0,0):', np.round((res[(0, 0, 0)] / (h * np.log(h) ** 2))[::len(hs) // 5].real, 4), ' R_3 + 6h ln h - 6Bh - 4h:', np.round(((R3+6*h*np.log(h)-6*B*h-4*h) / (h * np.log(h) ** 2))[::len(hs) // 5], 4))
print('%d s' % (time.time() - t0))
