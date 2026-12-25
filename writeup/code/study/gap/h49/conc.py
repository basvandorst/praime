"""gapH49: concentration of X_v = h(v)(k1 + k2 s_v) over primitive directions (hypothesis D'), and pair
resonance counts #{(v,w): |X_v + Y_w| < eta} for small k, disc vs rotated ellipse. Also exact ties."""
import sys, json, math
import numpy as np

A, B, ALPHA = 1.0, 0.6, 0.3
c, s = math.cos(ALPHA), math.sin(ALPHA)


def h_ellipse(px, py):
    # support function of the rotated ellipse: h(v) = sqrt(a^2 <v,u1>^2 + b^2 <v,u2>^2)
    u1 = px * c + py * s
    u2 = -px * s + py * c
    return np.sqrt(A * A * u1 * u1 + B * B * u2 * u2)


def h_disc(px, py):
    return np.hypot(px, py)


def primitive_dirs(T):
    # v = (p', -q) primitive with T <= |v| < 2T, all directions (closed curve)
    rng = np.arange(-2 * T, 2 * T + 1)
    P, Qm = np.meshgrid(rng, rng, indexing="ij")
    P = P.ravel(); Qm = Qm.ravel()
    n = P * P + Qm * Qm
    ok = (n >= T * T) & (n < 4 * T * T) & (np.gcd(np.abs(P), np.abs(Qm)) == 1)
    return P[ok], Qm[ok], n[ok]


def shifts(P, Qm, n):
    # v = (p', -q) with p' = P, q = -Qm ... use generic: v = (a, b) primitive; e with <e, v> = 1; w = (-b, a) (|w| = t, <v,w>=0);
    # N = <e, w>; s = (N mod t^2)/t^2.  Convention differs from PROOF.md by sign only; equidistribution unaffected.
    out = np.empty(len(P), dtype=np.float64)
    for i in range(len(P)):
        a, b = int(P[i]), int(Qm[i])
        # extended gcd: alpha*a + beta*b = 1
        g, x, y = egcd(a, b)
        if g < 0:
            x, y = -x, -y
        e = (x, y)
        w = (-b, a)
        N = e[0] * w[0] + e[1] * w[1]
        t2 = int(n[i])
        out[i] = (N % t2) / t2
    return out


def egcd(a, b):
    if b == 0:
        return a, 1, 0
    g, x, y = egcd(b, a % b)
    return g, y, x - (a // b) * y


def max_window_count(X, eta):
    Xs = np.sort(X)
    j = np.searchsorted(Xs, Xs + eta, side="left")
    return int((j - np.arange(len(Xs))).max())


def pair_count(X, Y, eta):
    # #{(i,j): |X_i + Y_j| < eta}
    Xs = np.sort(X)
    Z = -Y
    lo = np.searchsorted(Xs, Z - eta, side="left")
    hi = np.searchsorted(Xs, Z + eta, side="right")
    return int((hi - lo).sum())


def main():
    T = int(sys.argv[1])
    P, Qm, n = primitive_dirs(T)
    sv = shifts(P, Qm, n)
    D = len(P)
    res = dict(T=T, D=D)
    for name, hf in (("disc", h_disc), ("ellipse", h_ellipse)):
        h = hf(P.astype(float), Qm.astype(float))
        r = dict()
        for (k1, k2) in ((1, 0), (0, 1), (1, 1), (2, -1)):
            X = h * (k1 + k2 * sv)
            rng_len = float(X.max() - X.min())
            ent = dict(range=rng_len)
            for eta in (0.1, 0.01):
                mx = max_window_count(X, eta)
                ent[f"maxcount_eta{eta}"] = mx
                ent[f"maxcount_over_D_eta{eta}"] = mx / D
                ent[f"random_expect_eta{eta}"] = eta * D / rng_len
            # exact ties: pairs with equal X (to 1e-9 relative)
            Xs = np.sort(X)
            ties = int(np.sum(np.abs(np.diff(Xs)) < 1e-9 * max(1.0, abs(Xs[0]))))
            ent["tie_adjacent_pairs"] = ties
            r[f"k{k1},{k2}"] = ent
        # pair resonances
        pr = dict()
        for k in ((1, 0, -1, 0), (0, 1, 0, -1), (1, 0, 0, 1), (1, 1, -1, -1), (1, -1, 1, -1), (2, 1, -1, -2)):
            X = h * (k[0] + k[1] * sv)
            Y = h * (k[2] + k[3] * sv)
            e = dict()
            rng_len = float((X.max() - X.min()) + (Y.max() - Y.min()))
            for eta in (0.01, 0.001):
                cnt = pair_count(X, Y, eta)
                # remove self-pairs v = w (X_v + Y_v small only if structured; count separately)
                selfc = int(np.sum(np.abs(X + Y) < eta))
                e[f"pairs_eta{eta}"] = cnt - selfc
                e[f"pairs_over_D2_eta{eta}"] = (cnt - selfc) / D**2
                e[f"random_expect_over_D2_eta{eta}"] = 2 * eta / rng_len
                e[f"self_eta{eta}"] = selfc
            exact = pair_count(X, Y, 1e-9) - int(np.sum(np.abs(X + Y) < 1e-9))
            e["exact_pairs"] = exact
            e["exact_over_D"] = exact / D
            pr["k" + ",".join(map(str, k))] = e
        res[name] = dict(single=r, pairs=pr)
    json.dump(res, open(f"conc_{T}.json", "w"), indent=1)
    # compact print
    for name in ("disc", "ellipse"):
        print(name, "D =", D)
        for kk, ent in res[name]["single"].items():
            print("  ", kk, "max/D eta=.1: %.4f (rand %.4f)  eta=.01: %.4f (rand %.4f) ties %d" % (
                ent["maxcount_over_D_eta0.1"], ent["random_expect_eta0.1"] / D,
                ent["maxcount_over_D_eta0.01"], ent["random_expect_eta0.01"] / D, ent["tie_adjacent_pairs"]))
        for kk, e in res[name]["pairs"].items():
            print("  ", kk, "pairs/D^2 eta=.01: %.2e (rand %.2e) eta=.001: %.2e (rand %.2e) exact/D %.3f" % (
                e["pairs_over_D2_eta0.01"], e["random_expect_over_D2_eta0.01"],
                e["pairs_over_D2_eta0.001"], e["random_expect_over_D2_eta0.001"], e["exact_over_D"]))


if __name__ == "__main__":
    main()
