"""POST-HOC diagnostic (not registered): where does the P7 dispersion anomaly live?
Split the x-range into octaves and report Var/mean^2 of the ND gaps in each.
Hypothesis: near x ~ A, Y/x^2 ~ 1, so consecutive x are correlated (three-distance
structure), while at the band foot Y/x^2 >> 1 and successive tests are independent."""
import json, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gaps import nd_list

def by_octave(Y, M):
    xs, lo, A = nd_list(Y, M)
    out = []
    k = 0
    while True:
        a = A >> (k + 1); b = A >> k
        if b <= lo: break
        a = max(a, lo)
        seg = [x for x in xs if a < x <= b]
        if len(seg) > 200:
            g = [seg[i+1]-seg[i] for i in range(len(seg)-1)]
            m = sum(g)/len(g); v = sum((t-m)**2 for t in g)/len(g)
            out.append({"octave": [a, b], "n": len(seg), "mean": round(m,3),
                        "var_over_mean2": round(v/m**2, 4),
                        "gamma_Y_over_x2": round(Y/(b*b), 3)})
        k += 1
    return out

if __name__ == "__main__":
    res = {}
    for Y in (18872027948494, 18932087165):
        for M in (32, 100):
            r = by_octave(Y, M)
            res["%d_M%d" % (Y, M)] = r
            print("Y=%d M=%d" % (Y, M))
            for d in r: print("   x in (%d, %d]  Y/x^2=%.3f  n=%d  Var/mean^2=%.4f"
                              % (d["octave"][0], d["octave"][1], d["gamma_Y_over_x2"], d["n"], d["var_over_mean2"]))
    json.dump(res, open("disp.json", "w"), indent=1)
