"""Idea 37: corrected run bookkeeping (C1), window-choice check (C7), certificate costs (C5/C6)."""
import json, math
import numpy as np
from mine import primes_in


def exact_identity(X, hs):
    """A_h = 2 * #{zero-runs that LIE INSIDE the scan}, counted with no overhang."""
    lo, hi = X, 2 * X
    pr = primes_in(lo - 1, hi + max(hs) + 2)
    rows = []
    for h in hs:
        # direct scan
        n = hi - lo + 1 + h
        ind = np.zeros(n + 1, dtype=np.int32)
        sel = pr[(pr > lo) & (pr <= hi + h)]
        ind[sel - lo] = 1
        c = np.cumsum(ind)
        ys = np.arange(lo, hi + 1) - lo
        dec = (c[ys + h] - c[ys]) >= 1
        alt = int(np.count_nonzero(dec[1:] != dec[:-1]))
        # runs strictly inside: p_i >= lo and p_{i+1} - h - 1 <= hi
        p = pr[(pr >= lo) & (pr <= hi)]
        nxt = pr[np.searchsorted(pr, p, side="right")]
        ok = (nxt - p >= h + 1) & (nxt - h - 1 <= hi)
        runs_in = int(np.count_nonzero(ok))
        # alternations along the prime sub-family (C7): sign changes of [gap <= h]
        g = np.diff(pr[(pr >= lo - 1) & (pr <= hi + 1)])
        small = g <= h
        alt_primes = int(np.count_nonzero(small[1:] != small[:-1]))
        rows.append({"h": h, "alternations": alt, "runs_inside": runs_in,
                     "alt_minus_2runs": alt - 2 * runs_in,
                     "alt_along_primes": alt_primes,
                     "ratio_primes_over_all": alt_primes / alt if alt else None})
        print("  h=%-4d alt=%-9d 2*runs_inside=%-9d diff=%-4d  alt_along_primes=%-8d ratio=%s"
              % (h, alt, 2 * runs_in, alt - 2 * runs_in, alt_primes,
                 ("%.4f" % (alt_primes / alt)) if alt else "-"))
    return rows


def certificates(Ys):
    rows = []
    for Y in Ys:
        L = math.log(Y); h = L * L
        T_ex = Y * L * L / h          # = Y
        T_emp = Y * L * L / L         # = Y log Y
        rows.append({"Y": Y, "ln Y": L, "h=ln^2Y": h, "T_existence": T_ex,
                     "T_emptiness": T_emp, "ratio": T_emp / T_ex,
                     "TheoremS_bound": Y / (L * L), "dichotomy_X_over_10h": Y / (10 * h)})
        print("  Y=%-6g  T_ex=%.3g  T_emp=%.3g  ratio=%.2f (ln Y=%.2f)   Thm S: T>>%.3g   X/(10h)=%.3g"
              % (Y, T_ex, T_emp, T_emp / T_ex, L, Y / (L * L), Y / (10 * h)))
    return rows


if __name__ == "__main__":
    HS = [1, 2, 4, 8, 16, 32, 64, 128]
    out = {}
    for X in (10 ** 6, 10 ** 7):
        print("X = %g" % X)
        out["identity_%g" % X] = exact_identity(X, HS)
    print("certificate costs:")
    out["certificates"] = certificates([1e8, 1e10, 1e12])
    json.dump(out, open("an.json", "w"), indent=1, default=float)
