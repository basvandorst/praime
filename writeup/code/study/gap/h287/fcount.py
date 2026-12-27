"""h287: is |F| computable without enumerating F?  Exact integers for every predicate."""
import json, math, random, sys
from fractions import Fraction as Fr
from mpmath import mp, mpf
mp.dps = 50

def icbrt(n):
    if n <= 0: return 0
    r = int(round(n ** (1.0/3)))
    while r**3 > n: r -= 1
    while (r+1)**3 <= n: r += 1
    return r

def piece_len(Y, x0):
    """largest ell with Y*ell^3 <= x0^3*(x0+ell)  (error-1 cut, exact)"""
    lo, hi = 1, icbrt(x0**4 // Y) + 4
    while Y*hi**3 <= x0**3*(x0+hi): hi *= 2
    while lo < hi:
        mid = (lo+hi+1)//2
        if Y*mid**3 <= x0**3*(x0+mid): lo = mid
        else: hi = mid-1
    return lo

def analyse(Y, x0, ell):
    """exact enumeration: |F|, sum floor(P2), sum floor(Q), predicate agreement"""
    D = x0**3
    sP = sQ = nF = 0
    agree = True; pts = 0
    for t in range(ell):
        N = Y*(x0*x0 - x0*t + t*t)
        q, r = divmod(N, D)
        fQ = Y // (x0+t)
        sP += q; sQ += fQ
        mism1 = (r*(x0+t) < Y*t**3)            # 327's predicate
        mism2 = (q - fQ == 1)                  # the actual floor mismatch
        if mism1 != mism2: agree = False
        if mism1: nF += 1
        pts += 1
    return nF, sP, sQ, agree, pts

def sum_delta(Y, x0, ell):
    """closed form: (Y/x0^3)[S2 - x0 S1 + x0^2 ell] - Y*H,  H = sum 1/(x0+t)"""
    n = ell-1
    S1 = n*(n+1)//2
    S2 = n*(n+1)*(2*n+1)//6
    rat = Fr(Y, x0**3) * (S2 - x0*S1 + x0*x0*ell)
    H = mp.fsum([mpf(1)/ (x0+t) for t in range(ell)])
    return mpf(rat.numerator)/mpf(rat.denominator) - mpf(Y)*H

def ap_prefix(Y, x0, ell):
    """longest arithmetic-progression prefix of Y t^3 mod x0^3"""
    D = x0**3
    v = [(Y*t**3) % D for t in range(min(ell, 60))]
    if len(v) < 3: return len(v)
    d = v[1]-v[0]; L = 2
    for i in range(2, len(v)):
        if v[i]-v[i-1] == d: L += 1
        else: break
    return L

def run(Y, tag, npieces=25):
    x0 = math.isqrt(Y)
    gamma = mpf(Y)/mpf(x0)**3
    out = {"Y": Y, "tag": tag, "x0": x0,
           "gamma_inv_sqrt_over_Y14": float(gamma**mpf(-0.5)/mpf(Y)**mpf(0.25)),
           "pieces": [], "p1_fail": 0, "p2_fail": 0, "pts": 0, "ap": []}
    x = x0
    for _ in range(npieces):
        ell = piece_len(Y, x)
        if ell < 20:
            x += max(ell, 1); continue
        nF, sP, sQ, agree, pts = analyse(Y, x, ell)
        sd = sum_delta(Y, x, ell)
        if sP - sQ != nF: out["p1_fail"] += 1
        if not agree: out["p2_fail"] += 1
        out["pts"] += pts
        E = mpf(nF) - sd
        # Erdos-Turan + VdC(A) bound, H chosen to balance: floor term 2.6*gamma^(-1/2)
        g = mpf(Y)/mpf(x)**3
        Hopt = max(1.0, float((mpf(1)/(2*g))**mpf(1/3)))
        bound = float(mpf(ell)/Hopt + 2*mpf(ell)*mp.sqrt(g*Hopt) + mpf('2.6')/mp.sqrt(g))
        out["pieces"].append({"x0": x, "ell": ell, "nF": nF, "F_over_ell": nF/ell,
                              "sum_delta": float(sd), "E": float(E),
                              "absE_over_sqrt_ell": float(abs(E))/math.sqrt(ell),
                              "vdc_bound": bound, "bound_over_absE": bound/max(float(abs(E)), 1e-9)})
        out["ap"].append(ap_prefix(Y, x, ell))
        x += ell
    ells = [p["ell"] for p in out["pieces"]]
    fo = sorted(p["F_over_ell"] for p in out["pieces"])
    ae = sorted(p["absE_over_sqrt_ell"] for p in out["pieces"])
    out["n_pieces"] = len(ells)
    out["mean_F_over_ell"] = sum(p["F_over_ell"] for p in out["pieces"])/len(ells)
    out["sd_F_over_ell"] = (sum((p["F_over_ell"]-out["mean_F_over_ell"])**2 for p in out["pieces"])/(len(ells)-1))**0.5
    out["median_absE_over_sqrt_ell"] = ae[len(ae)//2]
    out["min_bound_over_absE"] = min(p["bound_over_absE"] for p in out["pieces"])
    out["ell_range"] = [min(ells), max(ells)]
    return out

if __name__ == "__main__":
    which = sys.argv[1]
    rnd = random.Random(613229)
    Yrand = rnd.randrange(4*10**9, 6*10**9)
    Yheld = rnd.randrange(9*10**11, 2*10**12)
    if which == "main":
        res = [run(10**8, "1e8"), run(10**10, "1e10"), run(Yrand, "random_%d" % Yrand)]
    else:
        res = [run(Yheld, "heldout_%d" % Yheld, npieces=12)]
    json.dump(res, open("f_%s.json" % which, "w"), indent=1)
    for r in res:
        print("%-22s pieces=%2d ell=%s  mean|F|/ell=%.4f (sd %.4f)  med|E|/sqrt(ell)=%.3f  "
              "P1fail=%d P2fail=%d pts=%d  g^-.5/Y^.25=%.4f  min bound/|E|=%.2f  AP=%s"
              % (r["tag"], r["n_pieces"], r["ell_range"], r["mean_F_over_ell"], r["sd_F_over_ell"],
                 r["median_absE_over_sqrt_ell"], r["p1_fail"], r["p2_fail"], r["pts"],
                 r["gamma_inv_sqrt_over_Y14"], r["min_bound_over_absE"], sorted(set(r["ap"]))))
