# Pair sum outside the major-major block via the cross term E_k[S_k S_k^maj] and its shift-family derivation.
# Per k (class 1, peak band): S = sum_p (p/k); S^maj = (2/sqrt k) sum_{m in A} chi(m) X(m) = sum_p M_p; M_p = major-arc part of (p/k).
# Identities (checked):  pair = (1/P) sum_{p != p'} [(p/k)(p'/k) - M_p M_p'] = V - (S^maj)^2/P + E_p M_p^2 = 2 pair_MN + pair_NN.
# Data-free prediction of E_k[S S^maj]/P: on an arc m v = u k + t, (p/k) chi(m) = chi_k((p-k) t v) = +1 for the shift family
# p - k = +-c j^2, c = core(|t| v), and averages to 0 for the other primes; so E_k[S chi(m)] ~ E N_c(k) (HL count, mean singular
# series Prod_{q|c odd} q/(q-1) if q does not divide k else 0; j even). Prediction: (1/P) sum_{m in A} (2/sqrt k) X(m) E N_c(k),
# with X(m) measured (tests the shift mechanism) or X^PNT(m) (fully data-free).
# argv: x1 x2 nk seed tag
import numpy as np, math, sys, time, json
sys.path.insert(0, '/home/bas/praime/writeup/code/study/knots/z_primedual')
sys.path.insert(0, '/home/bas/praime/writeup/code/study/knots/z_minorminor')
from sympy import primerange, factorint
from common import spf_sieve, odd_squarefree, jacobi_col
from pnt_block_lite import c4, wwin_factory
x1, x2, nk, seed, tag = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
MODE = sys.argv[6] if len(sys.argv) > 6 else 'full'   # 'pred': data-free only (no prime symbol, no FFT of the primes)
cls = 1; xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); P = len(primes)
spf = spf_sieve(int(1.1 * xc) + 2)
ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf); pool = ks[ks % 4 == cls]
rng = np.random.default_rng(seed); nk = min(nk, len(pool)); kk = np.sort(rng.choice(pool, nk, replace=False))
SETS = [(12, 200), (24, 400), (64, 800)] if len(sys.argv) <= 7 else [(24, 400), (64, 800)]
VMAX, TMAX = 64, 800
arcs = [(u, v) for v in range(1, VMAX + 1) for u in range(0, v // 2 + 1) if math.gcd(u, v) == 1 and 2 * u <= v]
wwin, _ = wwin_factory(float(x1), float(x2))
c4tab = {(u, v): c4(u, v) for (u, v) in arcs}
# squarefree core table up to TMAX*VMAX and the odd-part singular-series factor
CM = TMAX * VMAX + 1
core = np.arange(CM, dtype=np.int64)
for q in primerange(2, int(CM ** 0.5) + 1):
    q2 = q * q; idx = np.arange(q2, CM, q2)
    while len(idx):
        core[idx] //= q2; idx = idx[(core[idx] % q2) == 0]
sfac = np.ones(CM); codd = np.ones(CM, dtype=np.int64)
for q in primerange(3, CM):
    sfac[q::q] *= q / (q - 1.0); codd[q::q] *= q
# only cores matter: sfac[c] for squarefree c (c's odd primes each once)
lnx = math.log(xc); dens = 2.0 / lnx
acc = {s: {k_: [] for k_ in ("V", "SSmaj", "Smaj2", "chiM", "EM2", "pair", "pairMN", "pairNN", "MM", "Pimaj",
                              "pred_meas", "pred_pnt", "pred_meas_nodiag", "single_pred")} for s in SETS}
t0 = time.time()
for k in kk:
    k = int(k); half = (k - 1) // 2
    mm = np.arange(1, half + 1, dtype=np.int64)
    if MODE != 'pred':
        cnt = np.bincount(primes % k, minlength=k).astype(np.float64)
        X = np.fft.fft(cnt).real
        chi = jacobi_col(k, mm, spf).astype(np.float64)
        chip = jacobi_col(k, primes, spf).astype(np.float64); S = float(chip.sum())
        V = (S * S - float((chip * chip).sum())) / P   # (p/k)^2 = 1 except p = k
    owner_v = np.zeros(half + 1, dtype=np.int32); owner_t = np.full(half + 1, 10 ** 9, dtype=np.int64); owner_u = np.zeros(half + 1, dtype=np.int64)
    for (u, v) in arcs:
        lo = u * k - TMAX; hi = u * k + TMAX
        mlo = -((-lo) // v); mhi = hi // v
        m_ = np.arange(max(mlo, 1), min(mhi, half) + 1, dtype=np.int64)
        if len(m_) == 0: continue
        tt = np.abs(m_ * v - u * k); free = owner_v[m_] == 0
        owner_v[m_[free]] = v; owner_t[m_[free]] = tt[free]; owner_u[m_[free]] = u
    ov = owner_v[1:]; ot = owner_t[1:]; ou = owner_u[1:]
    # shift-family expectation per m (depends on c = core(|t| v) and k only): E N_c(k)
    # count of even j >= 2 with x1 <= k + eps c j^2 < x2, continuous approximation, both signs
    for (Vc, T) in SETS:
        major = (ov > 0) & (ov <= Vc) & (ot <= T)
        mv = mm[major]; vv = ov[major].astype(np.int64); tt = ot[major]; uu = ou[major]
        tsgn = mv * vv - uu * k            # signed t
        if MODE != 'pred':
            a_maj = chi[major] * X[mv]
            Smaj = (2.0 / math.sqrt(k)) * a_maj.sum()
            cM = np.zeros(k); cM[mv] = chi[major]
            Mp = (2.0 / math.sqrt(k)) * np.fft.fft(cM).real[primes % k]
            chiM = float((chip * Mp).sum()) / P; EM2 = float((Mp * Mp).sum()) / P
            Smaj2 = Smaj * Smaj / P; SSmaj = S * Smaj / P
            pair = V - Smaj2 + EM2
            pairMN = (S * Smaj - Smaj * Smaj - P * chiM + P * EM2) / P
            Smin = S - Smaj; Np = chip - Mp
            pairNN = (Smin * Smin - float((Np * Np).sum())) / P
            assert abs(pair - (2 * pairMN + pairNN)) < 1e-6 * (1 + abs(pair))   # (p/k)^2 = 1 except p = k
            f = 4.0 / (k * P)
            MM = f * (a_maj.sum() ** 2 - (a_maj ** 2).sum()); Pimaj = f * (a_maj ** 2).sum()
            perv_meas = np.bincount(vv, weights=(2.0 / math.sqrt(k)) * S * a_maj / P, minlength=VMAX + 1)
        else:
            V = Smaj = chiM = EM2 = Smaj2 = SSmaj = pair = pairMN = pairNN = MM = Pimaj = float('nan'); perv_meas = np.full(VMAX + 1, np.nan)
        # prediction
        c = core[np.abs(tt) * vv]; valid = (c > 0) & (np.gcd(vv, k) == 1); c = np.where(valid, c, 1)
        sf = sfac[c] * (np.gcd(codd[c], k) == 1) * valid
        def cnt_even(lo_s, hi_s):   # number of even j >= 2 with lo_s <= c j^2 <= hi_s (per m)
            lo_s = np.maximum(lo_s, 4 * c); hi_s = np.maximum(hi_s, 0)
            jl = np.ceil(np.sqrt(lo_s / c) - 1e-9).astype(np.int64); jh = np.floor(np.sqrt(hi_s / c) + 1e-9).astype(np.int64)
            return np.maximum(jh // 2 - (jl - 1) // 2, 0)
        nj = cnt_even(x1 - k, x2 - 1 - k) + cnt_even(k - (x2 - 1), k - x1)   # both signs
        EN = nj * dens * sf
        w = (2.0 / math.sqrt(k)) * EN
        pred_meas = float((w * X[mv]).sum()) / P if MODE != 'pred' else float('nan')
        xp = (P * np.array([c4tab[(int(u_), int(v_))] for u_, v_ in zip(uu, vv)]) * wwin(tsgn / (vv * k))).real
        pred_pnt = float((w * xp).sum()) / P
        perv_pred = np.bincount(vv, weights=w * xp / P, minlength=VMAX + 1)
        d = acc[(Vc, T)]; d.setdefault("perv_meas", []).append(perv_meas); d.setdefault("perv_pred", []).append(perv_pred)
        # the single-prime (p'=p) share of X(m) is cos(2 pi p m/k) summed: its contribution to the family mechanism is the
        # Gauss diagonal 2|A|/k, handled separately: subtract the family-weighted diagonal estimate ~ (2|A|/k) * mean(EN)
        d = acc[(Vc, T)]
        for key, val in (("V", V), ("SSmaj", SSmaj), ("Smaj2", Smaj2), ("chiM", chiM), ("EM2", EM2), ("pair", pair), ("pairMN", pairMN),
                         ("pairNN", pairNN), ("MM", MM), ("Pimaj", Pimaj), ("pred_meas", pred_meas), ("pred_pnt", pred_pnt),
                         ("pred_meas_nodiag", float('nan')), ("single_pred", 2.0 * len(mv) / k)):
            d[key].append(val)
    if len(acc[SETS[0]]["V"]) % 50 == 0: print(f"  {len(acc[SETS[0]]['V'])} moduli, {time.time()-t0:.0f}s", flush=True)
se = lambda x: float(np.std(x) / math.sqrt(len(x))); mean = lambda x: float(np.mean(x))
out = {"cell": [x1, x2], "xc": xc, "P": P, "nk": int(nk), "sets": {}}
print(f"cell [{x1},{x2}) class 1 nk={nk} P={P}: V_1 = {mean(acc[SETS[0]]['V']):+.4f} ± {se(acc[SETS[0]]['V']):.4f}")
for s in SETS:
    d = acc[s]; o = {key: [mean(v), se(v)] for key, v in d.items() if not key.startswith("perv")}; out["sets"][f"{s[0]}_{s[1]}"] = o
    pm = np.mean(np.array(d["perv_meas"]), 0); pp = np.mean(np.array(d["perv_pred"]), 0)
    o["perv_meas"] = pm.tolist(); o["perv_pred"] = pp.tolist()
    if MODE != 'pred': print("    per v (meas | pred): " + "  ".join(f"v{v}:{pm[v]:+.3f}|{pp[v]:+.3f}" for v in range(1, s[0] + 1) if abs(pp[v]) > 0.002 or abs(pm[v]) > 0.01))
    print(f"(V,T)={s}: E[S S^maj]/P = {o['SSmaj'][0]:+.4f}±{o['SSmaj'][1]:.4f}  E[(S^maj)^2]/P = {o['Smaj2'][0]:+.4f} (MM {o['MM'][0]:+.4f} + Pi_maj {o['Pimaj'][0]:+.4f})  E[(p/k)M_p] = {o['chiM'][0]:+.4f} (2|A|/k {o['single_pred'][0]:.4f})  E[M^2] = {o['EM2'][0]:+.4f}")
    print(f"    pair = {o['pair'][0]:+.4f}±{o['pair'][1]:.4f} = 2 pair_MN ({o['pairMN'][0]:+.4f}±{o['pairMN'][1]:.4f}) + pair_NN ({o['pairNN'][0]:+.4f}±{o['pairNN'][1]:.4f})")
    print(f"    shift-family prediction of E[S S^maj]/P: with measured X {o['pred_meas'][0]:+.4f}±{o['pred_meas'][1]:.4f} (minus diagonal share {o['pred_meas_nodiag'][0]:+.4f}); data-free PNT X {o['pred_pnt'][0]:+.4f}±{o['pred_pnt'][1]:.4f}")
json.dump(out, open(f"pm_{tag}.json", "w"), indent=1)
