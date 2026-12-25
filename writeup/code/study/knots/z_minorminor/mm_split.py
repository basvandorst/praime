# Minor-minor pair sum of the Gauss expansion, split exactly per modulus.
# Per k (class 1 moduli, primes p = 1 mod 4 in the cell): X(n) = Re sum_p e(pn/k) by one FFT; a(m) = chi_k(m) X(m), m <= (k-1)/2;
# major arcs m v = u k + t (v <= V, |t| <= T) as in z_minor/minor.py; minor set = complement; f = 4/(kP).
#   mm_raw(V,T) = f [ (sum_minor a)^2 - sum_minor a^2 ]                       (the z_minor column mm + G)
# Split 1 (exact):  with c(m) = chi_k(m) 1_minor(m) and y_p = Re chat(p) = sum_minor chi_k(m) cos(2 pi p m / k):
#   sum_minor a = sum_p y_p, so mm_raw = f sum_p y_p^2 - f sum_minor a^2  +  f sum_{p != p'} y_p y_p'
#                         = [single-prime net]                            +  [prime-pair part]
#   N_p = (2/sqrt k) y_p is the minor-arc part of the symbol (p/k) = M_p + N_p; f sum_p y_p^2 = E_p[N_p^2].
# Split 2 (exact): pairs (m, m') with m m' a square (same squarefree kernel g: m = g a^2, m' = g b^2, gcd(a,b) = 1) vs the rest;
#   the square pairs by class (a, b), a < b <= B; their single-prime part uses X(g(b^2 - a^2)) and X(g(a^2 + b^2)).
# argv: x1 x2 nk seed tag [B]
import numpy as np, math, sys, time, json
sys.path.insert(0, '/home/bas/praime/writeup/code/study/knots/z_primedual')
from sympy import primerange
from common import spf_sieve, odd_squarefree, jacobi_col
x1, x2, nk, seed, tag = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
B = int(sys.argv[6]) if len(sys.argv) > 6 else 12
cls = 1
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); P = len(primes)
spf = spf_sieve(int(1.1 * xc) + 2)
ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf); pool = ks[ks % 4 == cls]
rng = np.random.default_rng(seed); nk = min(nk, len(pool)); kk = np.sort(rng.choice(pool, nk, replace=False))
if len(sys.argv) > 7:   # explicit moduli file (registered sample), optionally a slice "file.npy:lo:hi"
    parts = sys.argv[7].split(':'); kk = np.load(parts[0])
    if len(parts) == 3: kk = kk[int(parts[1]):int(parts[2])]
    nk = len(kk)
halfmax = (int(kk[-1]) - 1) // 2
# squarefree kernel of n <= halfmax
ker = np.arange(halfmax + 1, dtype=np.int64)
for q in primerange(2, int(halfmax ** 0.5) + 1):
    q2 = q * q; idx = np.arange(q2, halfmax + 1, q2)
    while len(idx):
        ker[idx] //= q2
        idx = idx[(ker[idx] % q2) == 0]
classes = [(a, b) for b in range(2, B + 1) for a in range(1, b) if math.gcd(a, b) == 1]
SETS = [(24, 400), (64, 800)]
VMAX, TMAX = 64, 800
arcs = [(u, v) for v in range(1, VMAX + 1) for u in range(0, v // 2 + 1) if math.gcd(u, v) == 1 and 2 * u <= v]
from pnt_block_lite import c4, wwin_factory
wwin, _ = wwin_factory(float(x1), float(x2))
c4tab = {(u, v): c4(u, v) for (u, v) in arcs}; c4tab2 = {(u, v): c4((2 * u) % v if v > 1 else 0, v) for (u, v) in arcs}
acc = {s: {"D2": [], "D2_pnt": [], "EM2": [], "chiM": [], "parsev_maj": [], "parsev_maj_pnt": [], "nmaj": [], "mm_raw": [], "single_net": [], "pair": [], "EN2": [], "parsev_min": [], "sq": [], "sq_single": [], "sq_pair": [],
           "rest": [], "cls": {c: [] for c in classes}, "cls_single": {c: [] for c in classes}, "nmin": []} for s in SETS}
Vks = []; Rs = []; Gs = []; MMs = {s: [] for s in SETS}
t0 = time.time()
for k in kk:
    k = int(k); half = (k - 1) // 2
    cnt = np.bincount(primes % k, minlength=k).astype(np.float64)
    X = np.fft.fft(cnt).real                       # X(n), n = 0..k-1, even in n
    mm = np.arange(1, half + 1, dtype=np.int64)
    chi = jacobi_col(k, mm, spf).astype(np.float64)
    a = chi * X[1:half + 1]; a2 = a * a
    chip = jacobi_col(k, primes, spf).astype(np.float64); S = int(chip.sum())
    f = 4.0 / (k * P); Aall = a.sum()
    G = f * float((X[1:half + 1][chi == 0] ** 2).sum())
    Vk = (S * S - P) / P
    owner_v = np.zeros(half + 1, dtype=np.int32); owner_t = np.full(half + 1, 10 ** 9, dtype=np.int64)
    for (u, v) in arcs:
        lo = u * k - TMAX; hi = u * k + TMAX
        mlo = -((-lo) // v); mhi = hi // v
        m_ = np.arange(max(mlo, 1), min(mhi, half) + 1, dtype=np.int64)
        if len(m_) == 0: continue
        tt = np.abs(m_ * v - u * k)
        free = owner_v[m_] == 0
        owner_v[m_[free]] = v; owner_t[m_[free]] = tt[free]
    ov = owner_v[1:]; ot = owner_t[1:]
    Vks.append(Vk); Gs.append(G)
    for (V, T) in SETS:
        major = (ov > 0) & (ov <= V) & (ot <= T); minor = ~major
        AM = a[major].sum(); MM = f * (AM * AM - a2[major].sum()); MMs[(V, T)].append(MM)
        cM = np.zeros(k); cM[1:half + 1] = chi * major
        yM = np.fft.fft(cM).real[primes % k]
        d = acc[(V, T)]
        d["EM2"].append(f * float((yM * yM).sum())); d["chiM"].append(f * float((yM * chip).sum()) * (k ** 0.5) / 2.0)
        d["parsev_maj"].append(f * a2[major].sum()); d["nmaj"].append(int(major.sum()))
        # data-free Parseval mass of the arcs: X^PNT(m) = Re[P c4(u,v) What(t/(v k))]
        sel = major; mv = mm[sel]; vv = ov[sel]; uu = np.rint((mv * vv - np.sign(mv * vv) * 0) / k).astype(np.int64)
        tt = mv * vv - uu * k
        cc = np.array([c4tab[(int(u_), int(v_))] for u_, v_ in zip(uu, vv)])
        xp = (P * cc * wwin(tt / (vv * k))).real
        d["parsev_maj_pnt"].append(f * float((xp * xp).sum()))
        # doubled-frequency term: D2 = (2/(kP)) sum_{m in A} X(2m)  (measured, and data-free with c4(2u, v), What(2t/(vk)))
        d["D2"].append(0.5 * f * float(X[(2 * mv) % k].sum()))
        cc2 = np.array([c4tab2[(int(u_), int(v_))] for u_, v_ in zip(uu, vv)])
        d["D2_pnt"].append(0.5 * f * float((P * cc2 * wwin(2 * tt / (vv * k))).real.sum()))
        Amin = a[minor].sum(); s2 = a2[minor].sum()
        mm_raw = f * (Amin * Amin - s2)
        c = np.zeros(k); c[1:half + 1] = chi * minor
        y = np.fft.fft(c).real[primes % k]
        assert abs(y.sum() - Amin) < 1e-6 * max(1.0, abs(Amin)), (y.sum(), Amin)
        EN2 = f * float((y * y).sum()); single_net = EN2 - f * s2; pair = f * (y.sum() ** 2 - (y * y).sum())
        # square pairs: same kernel
        km = ker[mm[minor]]; am = a[minor]
        Bg = np.bincount(km, weights=am); sq = f * (float((Bg * Bg).sum()) - s2)
        d["mm_raw"].append(mm_raw); d["single_net"].append(single_net); d["pair"].append(pair); d["EN2"].append(EN2)
        d["parsev_min"].append(f * s2); d["sq"].append(sq); d["rest"].append(mm_raw - sq); d["nmin"].append(int(minor.sum()))
        # classes (a, b): m = g a^2, m' = g b^2
        sq_single = 0.0; sq_tot = 0.0
        for (aa, bb) in classes:
            gmax = half // (bb * bb)
            if gmax < 1:
                d["cls"][(aa, bb)].append(0.0); d["cls_single"][(aa, bb)].append(0.0); continue
            g = np.arange(1, gmax + 1, dtype=np.int64)
            m1 = g * aa * aa; m2 = g * bb * bb
            ok = minor[m1 - 1] & minor[m2 - 1]
            val = 2 * f * float((a[m1[ok] - 1] * a[m2[ok] - 1]).sum())
            # single-prime part of this class: 2 f sum_g chi(m1)chi(m2) * (1/2)[X(g(b^2-a^2)) + X(g(a^2+b^2))]
            w = chi[m1[ok] - 1] * chi[m2[ok] - 1]
            n1 = (g[ok] * (bb * bb - aa * aa)) % k; n2 = (g[ok] * (aa * aa + bb * bb)) % k
            vs = f * float((w * (X[n1] + X[n2])).sum())
            d["cls"][(aa, bb)].append(val); d["cls_single"][(aa, bb)].append(vs); sq_tot += val; sq_single += vs
        d["sq_single"].append(sq_single); d["sq_pair"].append(sq_tot - sq_single)
    if len(Vks) % 50 == 0: print(f"  {len(Vks)} moduli, {time.time()-t0:.0f}s", flush=True)
se = lambda x: float(np.std(x) / math.sqrt(len(x)))
mean = lambda x: float(np.mean(x))
out = {"cell": [x1, x2], "xc": xc, "P": P, "nk": nk, "V1": [mean(Vks), se(Vks)], "G": [mean(Gs), se(Gs)], "sets": {}}
print(f"cell [{x1},{x2}) class 1 nk={nk} P={P} xc={xc:.0f}: V_1 = {mean(Vks):+.4f} ± {se(Vks):.4f}, G = {mean(Gs):+.4f}  t={time.time()-t0:.0f}s")
for s in SETS:
    d = acc[s]; o = {}
    for key in ("D2", "D2_pnt", "EM2", "chiM", "parsev_maj", "parsev_maj_pnt", "nmaj", "mm_raw", "single_net", "pair", "EN2", "parsev_min", "sq", "sq_single", "sq_pair", "rest", "nmin"):
        o[key] = [mean(d[key]), se(d[key])]
    o["MM"] = [mean(MMs[s]), se(MMs[s])]
    o["cls"] = {f"{a}_{b}": [mean(d["cls"][(a, b)]), se(d["cls"][(a, b)])] for (a, b) in classes}
    o["cls_single"] = {f"{a}_{b}": [mean(d["cls_single"][(a, b)]), se(d["cls_single"][(a, b)])] for (a, b) in classes}
    out["sets"][f"{s[0]}_{s[1]}"] = o
    print(f" (V,T)=({s[0]},{s[1]}): MM = {o['MM'][0]:+.4f}  mm_raw = {o['mm_raw'][0]:+.4f} ± {o['mm_raw'][1]:.4f}  [minor points {o['nmin'][0]:.0f}]")
    print(f"    E[M_p^2] = {o['EM2'][0]:+.4f}, E[(p/k) M_p] = {o['chiM'][0]:+.4f}, 1 - 2E[(p/k)M] + E[M^2] = {1 - 2*o['chiM'][0] + o['EM2'][0]:+.4f} (= E[N^2] {o['EN2'][0]:+.4f}); random-phase 2#minor/k = {2*o['nmin'][0]/xc:+.4f}; Delta_M = 2#maj/k - E[M^2] = {2*o['nmaj'][0]/xc - o['EM2'][0]:+.4f} vs -D2 = {-o['D2'][0]:+.4f} (data-free -D2^PNT {-o['D2_pnt'][0]:+.4f}); Parseval major = {o['parsev_maj'][0]:+.4f} (data-free PNT {o['parsev_maj_pnt'][0]:+.4f}), points {o['nmaj'][0]:.0f}")
    print(f"    single-prime net = E[N_p^2] - Parseval_min = {o['EN2'][0]:+.4f} - {o['parsev_min'][0]:+.4f} = {o['single_net'][0]:+.4f} ± {o['single_net'][1]:.4f};  prime-pair part = {o['pair'][0]:+.4f} ± {o['pair'][1]:.4f}")
    print(f"    square pairs (same kernel) = {o['sq'][0]:+.4f} ± {o['sq'][1]:.4f}  (classes b<={B}: {sum(v[0] for v in o['cls'].values()):+.4f}; their single-prime part {o['sq_single'][0]:+.4f}, pair part {o['sq_pair'][0]:+.4f});  rest (mm' not square) = {o['rest'][0]:+.4f} ± {o['rest'][1]:.4f}")
    big = sorted(o["cls"].items(), key=lambda kv: -abs(kv[1][0]))[:16]
    print("    largest classes (a,b): " + "; ".join(f"({c}) {v[0]:+.4f}±{v[1]:.4f} [1p {o['cls_single'][c][0]:+.4f}]" for c, v in big))
json.dump(out, open(f"mm_{tag}.json", "w"), indent=1)
