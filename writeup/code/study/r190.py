"""Round 190 (preregister/round190.txt): class shares of consecutive-prime gaps mod 3, 5, 7 and the pair event
{g1 != 0, g1 + g2 = 0 mod 3} on the primes, against (D) the discrete law S e^(-d/lam) and (C) the conditioned law
(round 47 order 2 in 1D, round 180 order 1 in 2D). usage: R190_L0=1e9 R190_L1=1.1e9 R190_OUT=r190_1e9.json python3 r190.py"""
import os, json, math, time
import numpy as np
import common as C
import r47, theory2 as T2

OUT = r47.OUT; PP = r47.PP
L0 = int(float(os.environ.get('R190_L0', 1e9))); L1 = int(float(os.environ.get('R190_L1', 1.1e9)))
PATH = os.path.join(OUT, os.environ.get('R190_OUT', 'r190_1e9.json'))
MODS = (3, 5, 7)
CLS_ALL = np.array([a for a in range(PP) if math.gcd(a, PP) == 1], dtype=np.int64)


def data(G):
    cnt = {q: np.zeros(q, np.int64) for q in MODS}; carry = np.zeros(0, np.int64); n = 0; pairs = 0; ev = 0
    for s in range(L0, L1, 10 ** 8):
        P = np.nonzero(C.primes_mask(s, min(10 ** 8, L1 - s)))[0].astype(np.int64) + s
        Q = np.concatenate([carry, P]); g = np.diff(Q); n += len(g)
        for q in MODS:
            cnt[q] += np.bincount(g % q, minlength=q)
        g1, g2 = g[:-1], g[1:]; ok = g1 + g2 <= G; pairs += int(ok.sum())
        ev += int(np.count_nonzero(ok & (g1 % 3 != 0) & ((g1 + g2) % 3 == 0)))
        carry = Q[-2:]
    return {str(q): (cnt[q] / n).tolist() for q in MODS}, n, pairs, ev


def law_discrete(lam, H):
    d = np.arange(2, H + 1, 2); S = T2.S_many(np.stack([np.zeros_like(d), d], 1)); w = S * np.exp(-d / lam); w /= w.sum()
    return {str(q): [float(w[d % q == a].sum()) for a in range(q)] for q in MODS}


def law_cond(lam, H):
    hs = np.arange(2, H + 1, 2); w = np.array([r47.share(r47.setup(int(h)), lam, 2) for h in hs]); mass = float(w.sum()); w /= mass
    return {str(q): [float(w[hs % q == a].sum()) for a in range(q)] for q in MODS}, mass


def pair_laws(lam, G):
    """2D: event share under the discrete law and the conditioned order-1 law (round 180's loop, weights kept)."""
    rho0 = 1 / (lam * r47.RHO_DEN); wd = []; wc = []; ev = []
    for g1 in range(2, G, 2):
        for g2 in range(2, G - g1 + 1, 2):
            h = g1 + g2; S3 = float(r47.S_gt(np.array([[0, g1, h]]))[0]); S3full = float(T2.S_many(np.array([[0, g1, h]]))[0])
            ev.append(g1 % 3 != 0 and h % 3 == 0); wd.append(S3full * math.exp(-h / lam))
            if S3 == 0:
                wc.append(0.0); continue
            pts = np.array([i for i in range(2, h, 2) if i != g1], dtype=np.int64); n = len(pts)
            cls = CLS_ALL[(np.gcd(CLS_ALL + g1, PP) == 1) & (np.gcd(CLS_ALL + h, PP) == 1)]
            if n:
                s = r47.S_gt(np.stack([np.zeros(n, np.int64), np.full(n, g1), np.full(n, h), pts], 1)) / S3
                M = (np.gcd(cls[:, None] + pts[None, :], PP) == 1).astype(np.float64)
                logPi = M @ np.log1p(-rho0 * s)
            else:
                logPi = np.zeros(len(cls))
            wc.append(rho0 ** 2 * S3 * float(np.sum(np.exp(logPi))) / len(CLS_ALL))
    ev = np.array(ev); wd = np.array(wd); wc = np.array(wc); mass = float(wc.sum())
    return float(wd[ev].sum() / wd.sum()), float(wc[ev].sum() / mass), mass


if __name__ == '__main__':
    t0 = time.time()
    lam = float(np.mean(np.log(np.linspace(L0, L1, 1001)))); H = 2 * int(7 * lam); G = 2 * int(6 * lam)
    res = {'lambda': lam, 'L0': L0, 'L1': L1, 'H': H, 'G': G}
    dat, n, pairs, ev = data(G); res['data'] = dat; res['gaps'] = n; res['pairs_kept'] = pairs; res['pair_event_data'] = ev / pairs
    print('data: %d gaps, %d s' % (n, time.time() - t0), flush=True)
    res['discrete'] = law_discrete(lam, H); res['cond'], res['cond_mass'] = law_cond(lam, H)
    print('1D laws done, %d s' % (time.time() - t0), flush=True)
    res['rule'] = {str(q): [1 / (q - 1) - 0.5 * (q - 2) / (q - 1) * math.log(lam) / lam] for q in MODS}
    r1 = []; r2 = []
    for q in MODS:
        P = dat[str(q)][0]; se = math.sqrt(P * (1 - P) / n); zc = (P - res['cond'][str(q)][0]) / se; zd = (P - res['discrete'][str(q)][0]) / se
        r1.append(abs(zc) <= 3); r2.append(abs(zd) > 3)
        print('p = %d: data %.6f (se %.6f)  cond %.6f (z %+.2f)  discrete %.6f (z %+.2f)  rule %.6f' %
              (q, P, se, res['cond'][str(q)][0], zc, res['discrete'][str(q)][0], zd, res['rule'][str(q)][0]), flush=True)
        res['z_cond_%d' % q] = zc; res['z_disc_%d' % q] = zd
    res['R1_pass'] = all(r1); res['R2_pass'] = any(r2)
    pd, pc, mass = pair_laws(lam, G); P = res['pair_event_data']; se = math.sqrt(P * (1 - P) / pairs)
    res.update({'pair_event_discrete': pd, 'pair_event_cond1': pc, 'cond1_mass': mass, 'pair_se': se,
                'pair_rule': 0.25 + 0.25 * math.log(lam) / lam})
    res['R3_pass'] = bool((abs(P - pc) <= 3 * se or abs(P - pc) <= 0.002) and abs(P - pc) < abs(P - pd))
    print('pair event: data %.6f (se %.6f)  cond1 %.6f (mass %.4f)  discrete %.6f  rule %.6f' % (P, se, pc, mass, pd, res['pair_rule']))
    print('R1 %s  R2 %s  R3 %s' % (res['R1_pass'], res['R2_pass'], res['R3_pass']))
    res['seconds'] = time.time() - t0
    json.dump(res, open(PATH, 'w'), indent=1); print('written', PATH, '%d s' % res['seconds'])
