"""h245 / idea 20: the near-divisor correction — how many exceptional points are there?

Piece as in section 286: P(t) = Y(x0^2 - x0 t + t^2)/x0^3 = N_t/D, exact integers.
Exceptional point of resolution eps:  ||P(t)|| < eps,  tested EXACTLY as
    min(r, D-r) * Mden < c * D     with r = N_t mod D, eps = c/Mden.
Idea 20's own set (near-divisors of Y) is tested on the true function Y/x.
"""
import json, sys
import numpy as np

PI = np.pi


def piece(Y, x0):
    l = int(round((x0 ** 4 / Y) ** (1.0 / 3.0)))
    D = x0 ** 3
    N = [Y * (x0 * x0 - x0 * t + t * t) for t in range(l)]
    r = [n % D for n in N]
    dist = [min(ri, D - ri) if ri else 0 for ri in r]   # exact, in units of 1/D
    n_int = sum(1 for ri in r if ri == 0)
    return dict(l=l, D=D, r=r, dist=dist, n_int=n_int)


def n_exc(dist, D, eps_num, eps_den):
    """#{t : ||P(t)|| < eps_num/eps_den}, exact integer test."""
    thr = eps_num * D                      # compare dist*eps_den < eps_num*D
    return sum(1 for d in dist if d * eps_den < thr)


def run_main(scales, out):
    rows = []
    for Y, xs in scales:
        for x0 in xs:
            p = piece(Y, x0)
            l, D, dist = p["l"], p["D"], p["dist"]
            if l < 8:
                continue
            row = dict(Y=Y, x0=x0, l=l, n_int=p["n_int"])
            # C2: n_exc(1/M) vs 2l/M
            for M in (8, 16, 32, 64):
                row["n_exc_%d" % M] = n_exc(dist, D, 1, M)
            # C4: min_M [M + n_exc(1/M)] over M = 1..l   (sorted distances, one pass)
            ds = sorted(d / float(D) for d in dist)
            best, bestM = None, None
            for M in range(1, l + 1):
                k = np.searchsorted(ds, 1.0 / M)      # #{||P|| < 1/M}
                v = M + int(k)
                if best is None or v < best:
                    best, bestM = v, M
            row["minMcost"], row["argminM"] = best, bestM
            rows.append(row)
            print("Y=%.0e x0=%d l=%d n_int=%d  n_exc(1/32)=%d  minM=%d at M=%d"
                  % (Y, x0, l, p["n_int"], row["n_exc_32"], best, bestM), flush=True)
    json.dump(rows, open(out, "w"))


def run_corr(scales, out):
    """C7: correct every point with ||P|| < 2/M exactly; does exactness return at M <= 4 sqrt(l)?"""
    rows = []
    for Y, xs in scales:
        for x0 in xs:
            p = piece(Y, x0)
            l, D, dist, r = p["l"], p["D"], p["dist"], p["r"]
            if l < 8 or l > 3000:
                continue
            u = np.array([ri / float(D) for ri in r])
            psi = u - 0.5
            Psi = float(psi.sum())
            dd = np.array([d / float(D) for d in dist])
            Mcap = int(4 * np.sqrt(l)) + 1
            tw = 2.0 * PI * u
            # per-point truncated series, accumulated
            acc = np.zeros(l)
            okM, okMc = None, None
            for M in range(1, Mcap + 1):
                acc -= np.sin(M * tw) / (PI * M)
                if abs(acc.sum() - Psi) < 0.5 and okM is None:
                    okM = M
                exc = dd < 2.0 / M
                corrected = acc.sum() - acc[exc].sum() + psi[exc].sum()
                if abs(corrected - Psi) < 0.5 and okMc is None:
                    okMc = M
                    n_corr = int(exc.sum())
                if okM is not None and okMc is not None:
                    break
            rows.append(dict(Y=Y, x0=x0, l=l, okM=okM, okMc=okMc,
                             n_corr=(n_corr if okMc else None),
                             sqrtl=float(np.sqrt(l))))
            print("Y=%.0e l=%d  M_plain=%s  M_corrected=%s (n_corr=%s)  4sqrt(l)=%d"
                  % (Y, l, okM, okMc, rows[-1]["n_corr"], Mcap), flush=True)
    json.dump(rows, open(out, "w"))


def run_elem(Y, x0, l, delta, out):
    """C6: elementary location (one division per x) vs brute force over N."""
    mism, hits = 0, 0
    for x in range(x0, x0 + l):
        rem = Y % x
        elem = (rem <= delta) or (x - rem <= delta)
        brute = any((N % x) == 0 for N in range(Y - delta, Y + delta + 1))
        if elem != brute:
            mism += 1
        hits += 1 if brute else 0
    json.dump(dict(Y=Y, x0=x0, l=l, delta=delta, mismatches=mism, hits=hits),
              open(out, "w"))
    print("elementary vs brute force: %d mismatches, %d hits of %d x" % (mism, hits, l))


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "main":
        scales = [(10 ** 8, [2200, 3000, 4000, 5500, 7500, 10000]),
                  (10 ** 10, [12000, 17000, 24000, 33000, 55000, 100000]),
                  (10 ** 12, [120000, 170000, 240000, 330000, 550000, 1000000])]
        run_main(scales, "main.json")
    elif mode == "corr":
        scales = [(10 ** 8, [2200, 3000, 4000, 5500]),
                  (10 ** 10, [12000, 17000, 24000, 33000]),
                  (10 ** 12, [120000, 170000, 240000, 330000])]
        run_corr(scales, "corr.json")
    elif mode == "elem":
        run_elem(10 ** 10, 24000, 400, 50, "elem.json")
    elif mode == "heldout":
        run_main([(10 ** 13, [1800000, 2400000, 3162277])], "heldout.json")
