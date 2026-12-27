"""h247 / idea 22: aggregate the measurements and evaluate the registered clauses."""
import json, sys
import numpy as np


def load(tag):
    return json.load(open("%s.json" % tag))


def per_scale(rows, label):
    print("\n== %s ==" % label)
    Ys = sorted(set(r["Y"] for r in rows))
    for Y in Ys:
        g = [r for r in rows if r["Y"] == Y]
        R = np.array([r["R"] for r in g])
        M = np.array([r["M"] for r in g], dtype=float)
        gm = np.array([r["gauss_med"] for r in g])
        ps = np.array([abs(r["PsiM"]) / np.sqrt(r["l"]) for r in g])
        ni = np.array([r["n_int"] for r in g])
        c2 = max(r["c2_err"] for r in g)
        print(" Y=%.0e  n=%d  R med %.4f (min %.4f max %.4f)  R*lnM med %.3f"
              % (Y, len(g), np.median(R), R.min(), R.max(), np.median(R * np.log(M))))
        print("          gauss_med med %.3f [%.3f,%.3f]   |Psi_M|/sqrt(l) med %.4f"
              "   n_int med %.1f   max c2 err %.2e"
              % (np.median(gm), gm.min(), gm.max(), np.median(ps), np.median(ni), c2))
    return Ys


def fits(rows, label):
    l = np.array([r["l"] for r in rows], dtype=float)
    R = np.array([r["R"] for r in rows])
    bound = np.array([r["bound"] for r in rows])
    psiM = np.array([abs(r["PsiM"]) for r in rows])
    ok = psiM > 0
    print("\n-- fits (%s) --" % label)
    print(" log|Psi_M| ~ %.4f log l  (R^2 %.3f)"
          % tuple(_fit(np.log(l[ok]), np.log(psiM[ok]))))
    print(" log bound  ~ %.4f log l  (R^2 %.3f)"
          % tuple(_fit(np.log(l), np.log(bound))))
    print(" log R      ~ %.4f log l  (R^2 %.3f)"
          % tuple(_fit(np.log(l[ok]), np.log(R[ok]))))
    print(" bound/(sqrt(l) ln M) med %.4f"
          % np.median(bound / (np.sqrt(l) * np.log([r["M"] for r in rows]))))


def _fit(x, y):
    A = np.vstack([x, np.ones_like(x)]).T
    c = np.linalg.lstsq(A, y, rcond=None)[0]
    pred = A @ c
    ss = 1 - np.sum((y - pred) ** 2) / np.sum((y - y.mean()) ** 2)
    return c[0], ss


if __name__ == "__main__":
    tags = sys.argv[1:] or ["main", "ctrl"]
    allrows = []
    for t in tags:
        rows = load(t)
        per_scale(rows, t)
        fits(rows, t)
        allrows += rows
    print("\n== clauses ==")
    main_rows = [r for r in allrows if r["Y"] in (1e8, 1e10, 1e12)]
    print("C2 (identity < 1e-12): max err %.2e -> %s"
          % (max(r["c2_err"] for r in allrows),
             "HELD" if max(r["c2_err"] for r in allrows) < 1e-12 else "FAILED"))
    bad = [r for r in main_rows if r["R"] > 0.6]
    print("C3 (R <= 0.6 all main pieces): %d violations -> %s"
          % (len(bad), "HELD" if not bad else "FAILED"))
    for tag in tags:
        rows = [r for r in load(tag)]
        for Y in sorted(set(r["Y"] for r in rows)):
            g = [r for r in rows if r["Y"] == Y]
            rl = np.median([r["R"] * np.log(r["M"]) for r in g])
            print("   R*lnM at Y=%.0e (%s): %.3f -> %s"
                  % (Y, tag, rl, "in [0.2,3.0]" if 0.2 <= rl <= 3.0 else "OUT"))
    for tag in tags:
        rows = load(tag)
        for Y in sorted(set(r["Y"] for r in rows)):
            g = [r["gauss_med"] for r in rows if r["Y"] == Y]
            print("C4 median gauss at Y=%.0e (%s): %.3f -> %s"
                  % (Y, tag, np.median(g),
                     "HELD" if 0.5 <= np.median(g) <= 2.0 else "FAILED"))
