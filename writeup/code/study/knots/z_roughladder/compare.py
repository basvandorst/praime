# Compare the measured decomposition (decomp.py) with the HL pair model (hlpairs.py) and the generic ladder rule.
# Units: P E[.]/J^2 (= delta E[.]/J).  P per window = mean prime count (= 1 mod 4) over the same k's as decomp (stride).
# argv: XC stride tag [prime]  (with 'prime': also compare the prime level; without: integer levels only)
import json, sys, math, numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, odd_squarefree
from sympy import primerange
XC = int(sys.argv[1]); stride = int(sys.argv[2]); tag = sys.argv[3]; WITHP = len(sys.argv) > 4 and sys.argv[4] == "prime"
D = "/tmp/claude-1000/s/687288074341/scratchpad/z_roughladder/"
dl = json.load(open(D + f"decomp_{tag}_levels.json"))
dp = json.load(open(D + f"decomp_{tag}_prime.json")) if WITHP else None
LEV = [7, 31, 113, 499]; names = ["a0.3", "a1.0", "a2.0", "L"]
top = int(4.2 * XC) + 20
PR = np.array([p for p in primerange(5, top) if p % 4 == 1], dtype=np.int64)
spf = spf_sieve(int(1.06 * XC) + 2)
ks = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf)[::stride]
def Pwin(cls, name):
    kk = ks[ks % 4 == cls]
    if name == "L": x1 = np.zeros(len(kk), dtype=np.int64); x2 = 4 * kk
    else:
        a = float(name[1:]); x1 = np.ceil(kk * (1 - a / 2)).astype(np.int64); x2 = np.ceil(kk * (1 + a / 2)).astype(np.int64)
    return float(np.mean(np.searchsorted(PR, x2) - np.searchsorted(PR, x1)))
def F(q):
    a = q / (q * q - 1.0); b = 1.0 / (q + 1); n2 = (1 - 1.0 / q) ** 2
    g = (1 - 2 * a) / n2; sr = (1 - a) / n2; one = (1 - a - b) / (n2 * (1 - b)); both = 1 / n2
    return (1 - 1 / q) ** 2 * ((1 - 1 / q) * g + (1 / q) * sr) + 2 * (1 / q) * (1 - 1 / q) * one + (1 / q ** 2) * both
def ladder(z1, z2):
    v = 1.0
    for q in primerange(z1 + 1, (z2 if z2 != "prime" else 20000) + 1): v *= F(q)
    return v
print("generic ladder factors: 7->31 %.4f  31->113 %.4f  113->499 %.4f  499->prime %.4f  7->prime %.4f" % (ladder(7, 31), ladder(31, 113), ladder(113, 499), ladder(499, "prime"), ladder(7, "prime")))
rows = []
for cls in (1, 3):
    for name in names:
        r = dl[f"{name}|{cls}"]; P = Pwin(cls, name)
        J = np.array(r["J"]); f = P / J ** 2
        oro = np.array(r["E_oro"]) * f; X = np.array(r["E_X"]) * f; Dro = np.array(r["E_Dro"]) * f; Dsm = np.array(r["E_Dsm"]) * f
        osm = np.array(r["E_osm"]) * f
        CR = np.array(r["E_CR"]).sum(1) * f; CX = np.array(r["E_CX"]).sum(1) * f
        oro_se = np.array(r["E_oro_se"]) * f; X_se = np.array(r["E_X_se"]) * f
        levs = LEV[:]
        if WITHP:
            rp = dp[f"{name}|{cls}"]; fp = 1.0 / P
            oro = np.append(oro, rp["E_oro"][0] * fp); X = np.append(X, rp["E_X"][0] * fp); Dro = np.append(Dro, rp["E_Dro"][0] * fp)
            Dsm = np.append(Dsm, rp["E_Dsm"][0] * fp); osm = np.append(osm, rp["E_osm"][0] * fp)
            CR = np.append(CR, np.sum(rp["E_CR"][0]) * fp); CX = np.append(CX, np.sum(rp["E_CX"][0]) * fp)
            oro_se = np.append(oro_se, rp["E_oro_se"][0] * fp); X_se = np.append(X_se, rp["E_X_se"][0] * fp); levs = levs + ["prime"]
        mDro = []; mDsm = []; mCR = []; mCX = []
        for z in levs:
            try:
                h = json.load(open(D + f"hl_{XC}_c{cls}_{z}.json"))[name]
                mDro.append(h["Dro"]); mDsm.append(h["Dsm"]); mCR.append(sum(h["CR"])); mCX.append(sum(h["CX"]))
            except Exception:
                mDro.append(np.nan); mDsm.append(np.nan); mCR.append(np.nan); mCX.append(np.nan)
        mDro = np.array(mDro); mDsm = np.array(mDsm); mCR = np.array(mCR); mCX = np.array(mCX)
        R = oro - Dro - CR; XR = X - CX
        print(f"\n=== class {cls} window {name}  P={P:.0f}  levels {levs}")
        print("  own_ro meas :", np.round(oro, 4), " se", np.round(oro_se, 3))
        print("  D_ro   meas :", np.round(Dro, 4), "  model:", np.round(mDro, 4))
        print("  D_sm   meas :", np.round(Dsm, 4), "  model:", np.round(mDsm, 4))
        print("  sumCR  meas :", np.round(CR, 4), "  model:", np.round(mCR, 4))
        print("  R=oro-D-C   :", np.round(R, 4), "  ratios to level 7:", np.round(R / R[0], 4), " generic rule:", np.round([ladder(7, z) for z in levs], 4))
        print("  X      meas :", np.round(X, 4), " se", np.round(X_se, 3))
        print("  sumCX  meas :", np.round(CX, 4), "  model:", np.round(mCX, 4))
        print("  XR=X-CX     :", np.round(XR, 4), "  ratios to level 7:", np.round(XR / XR[0], 4))
        print("  own_sm meas :", np.round(osm, 4))
        rows.append(dict(cls=cls, name=name, P=P, levels=levs, oro=oro.tolist(), oro_se=oro_se.tolist(), Dro=Dro.tolist(), mDro=mDro.tolist(), Dsm=Dsm.tolist(), mDsm=mDsm.tolist(),
                         CR=CR.tolist(), mCR=mCR.tolist(), CX=CX.tolist(), mCX=mCX.tolist(), X=X.tolist(), X_se=X_se.tolist(), osm=osm.tolist()))
json.dump(rows, open(D + f"compare_{tag}.json", "w"), indent=1)
