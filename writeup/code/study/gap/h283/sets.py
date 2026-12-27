"""h283: the two correction sets at both cuts. Exact integers only, no floats in any test."""
import json, math, random, sys

def eps_le(Y, x0, t, num, den):
    """exact test eps(t) = Y t^3/(x0^3 (x0+t)) <= num/den"""
    return den * Y * t**3 <= num * x0**3 * (x0 + t)

def cut_len(Y, x0, num, den):
    """largest l >= 1 with eps(l-1) <= num/den, by doubling + bisect, exact"""
    lo, hi = 1, 2
    while eps_le(Y, x0, hi - 1, num, den): hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if eps_le(Y, x0, mid - 1, num, den): lo = mid
        else: hi = mid
    return lo

def piece(Y, x0, l, M):
    """exact census of S_-, S_+, F on t in [0,l)"""
    D = x0**3
    nS_m = nS_p = nF = 0; nFnotS = 0; maxjump = 0; minjump = 0
    for t in range(l):
        r = (Y * (x0*x0 - x0*t + t*t)) % D
        sm = (M * r < D); sp = (M * (D - r) < D)
        # mismatch: floor P != floor Q
        fP = (Y * (x0*x0 - x0*t + t*t)) // D
        fQ = Y // (x0 + t)
        j = fP - fQ
        maxjump = max(maxjump, j); minjump = min(minjump, j)
        f = (j != 0)
        # independent predicate: r*(x0+t) < Y t^3
        f2 = (r * (x0 + t) < Y * t**3)
        if f != f2: raise AssertionError("P3 fails at t=%d" % t)
        nS_m += sm; nS_p += sp; nF += f
        if f and not (sm or sp): nFnotS += 1
    return dict(l=l, M=M, S_m=nS_m, S_p=nS_p, S=nS_m+nS_p, F=nF, FnotS=nFnotS,
                maxjump=maxjump, minjump=minjump)

def run(Y, label, npieces=25):
    out = {"Y": Y, "label": label, "e1": [], "eM": []}
    x0 = math.isqrt(Y)
    for _ in range(npieces):
        l1 = cut_len(Y, x0, 1, 1)
        if l1 < 2: break
        # error-1 cut: M irrelevant to F; use M = 2*ceil(sqrt(l)) for the S census
        M1 = 2 * (math.isqrt(l1 - 1) + 1)
        out["e1"].append(piece(Y, x0, l1, M1))
        # error-1/M cut: self-consistent M = 2*ceil(sqrt(l_M))
        lM, M = l1, M1
        for _ in range(6):
            lM = cut_len(Y, x0, 1, M)
            Mn = 2 * (math.isqrt(max(lM - 1, 0)) + 1)
            if Mn == M: break
            M = Mn
        if lM >= 2: out["eM"].append(piece(Y, x0, lM, M))
        x0 += l1
    return out

if __name__ == "__main__":
    rnd = random.Random(827341)
    runs = []
    runs.append(run(10**8, "1e8"))
    runs.append(run(10**10, "1e10"))
    Yr = rnd.randrange(10**9, 10**10)
    runs.append(run(Yr, "random %d" % Yr))
    json.dump(runs, open("sets.json", "w"), indent=1)
    for r in runs:
        for key in ("e1", "eM"):
            ps = [p for p in r[key] if p["l"] >= 20]
            tl = sum(p["l"] for p in ps); tF = sum(p["F"] for p in ps)
            tS = sum(p["S"] for p in ps); tFnS = sum(p["FnotS"] for p in ps)
            mj = max(p["maxjump"] for p in r[key]); nj = min(p["minjump"] for p in r[key])
            print("%-22s %-3s pieces=%2d sum_l=%6d |F|/l=%.4f |S|=%5d |F|=%5d |F\\S|=%d jumps[%d,%d]"
                  % (r["label"], key, len(ps), tl, tF/tl if tl else 0, tS, tF, tFnS, nj, mj))
