"""h243 / idea 18: how many harmonics does an EXACT quadratic floor sum need?

Piece: P(t) = Y(x0^2 - x0 t + t^2)/x0^3 = N_t/D exactly (integers).
Target  S     = sum_t floor(P(t))          -- exact integer division
Identity:  S  = sum_t (P(t) - 1/2) - Psi,   Psi = sum_t psi(P(t)), psi(u)={u}-1/2
so round(S_M) = S  <=>  |Psi_M - Psi| < 1/2, with
Psi_M = -sum_{m=1..M} (1/(pi m)) sum_t sin(2 pi m u_t),  u_t = (N_t mod D)/D.
Working with the sawtooth sums alone removes all large-number cancellation:
Psi is O(l) and is computed from exact integer residues.
"""
import json, sys
import numpy as np

PI = np.pi


def piece(Y, x0):
    """Exact data for the degree-2 piece at x0. l = (x0^4/Y)^(1/3), the Taylor-error-1 length."""
    l = int(round((x0 ** 4 / Y) ** (1.0 / 3.0)))
    D = x0 ** 3
    t = np.arange(l, dtype=object)
    # N_t = Y*(x0^2 - x0*t + t^2), exact Python ints
    N = [Y * (x0 * x0 - x0 * int(tt) + int(tt) * int(tt)) for tt in t]
    res = np.array([n % D for n in N], dtype=float)  # exact residues, then float
    u = res / float(D)                               # in [0,1), accurate to ~1e-16
    S = sum(n // D for n in N)                       # exact floor sum
    Psi = float(sum((n % D) for n in N)) / float(D) - 0.5 * l
    n_int = sum(1 for n in N if n % D == 0)          # exact-integer points: psi = -1/2, series -> 0
    return dict(l=l, D=D, u=u, S=S, Psi=Psi, n_int=n_int)


def harmonic_curve(u, Mcap):
    """err(M) = |Psi_M - Psi| for M = 1..Mcap, returned as the running Psi_M."""
    out = np.empty(Mcap)
    acc = 0.0
    tw = 2.0 * PI * u
    for m in range(1, Mcap + 1):
        acc -= float(np.sin(m * tw).sum()) / (PI * m)
        out[m - 1] = acc
    return out


def analyse(Y, x0, Mcap):
    p = piece(Y, x0)
    u, Psi, l = p["u"], p["Psi"], p["l"]
    nrm = np.minimum(u, 1.0 - u)          # ||P(t)||
    mn = float(nrm.min())
    psiM = harmonic_curve(u, Mcap)
    err = np.abs(psiM - Psi)
    ok = err < 0.5
    first = int(np.argmax(ok)) + 1 if ok.any() else -1
    # stable: least M such that ok holds from there to Mcap
    stable = -1
    if ok.all():
        stable = 1
    elif ok.any():
        bad = np.nonzero(~ok)[0]
        last_bad = int(bad[-1])
        if last_bad + 1 < Mcap:
            stable = last_bad + 2
    q = np.nonzero(err < 0.25)[0]
    mstar = int(q[0]) + 1 if len(q) else -1
    return dict(Y=Y, x0=x0, l=l, minnorm=mn, S=p["S"], Psi=Psi, n_int=p["n_int"],
                M_first=first, M_stable=stable, M_quarter=mstar,
                err_at_sqrt_l=float(err[max(0, int(l ** 0.5) - 1)]),
                err_final=float(err[-1]), censored=int(first == -1))


def eps_break(Y, x0, Mcap, rng, trials=20):
    """Largest injected absolute per-harmonic error keeping round(S_M)=S in all trials.

    Noise eps in sum_t e(m P) contributes eps/(pi m) to Psi_M, so the induced error is
    at most eps*H_M/pi. Measured at M = M_quarter, where the truncation slack is ~1/4.
    """
    p = piece(Y, x0)
    u, Psi = p["u"], p["Psi"]
    psiM = harmonic_curve(u, Mcap)
    err = np.abs(psiM - Psi)
    q = np.nonzero(err < 0.25)[0]
    if not len(q):
        return None
    M = int(q[0]) + 1
    H = float(np.sum(1.0 / np.arange(1, M + 1)))
    base = psiM[M - 1]
    inv = 1.0 / (PI * np.arange(1, M + 1))
    best = 0.0
    for e in [10 ** (k / 8.0) for k in range(-40, 25)]:
        good = True
        for _ in range(trials):
            noise = rng.uniform(-e, e, M)
            if abs(base + float(np.dot(noise, inv)) - Psi) >= 0.5:
                good = False
                break
        if good:
            best = e
        else:
            break
    return dict(Y=Y, x0=x0, l=p["l"], M=M, H=H, eps_break=best,
                scaled=best * H / PI)


if __name__ == "__main__":
    mode = sys.argv[1]
    rng = np.random.default_rng(20261227)
    Mcap = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    rows = []
    if mode == "main":
        plan = [(10 ** 8, 2600, 10000, 30),
                (10 ** 10, 2600, 76000, 30),
                (10 ** 12, 12000, 240000, 30)]
        for Y, lo, hi, n in plan:
            xs = np.unique(np.round(np.exp(rng.uniform(np.log(lo), np.log(hi), n))).astype(np.int64))
            for x0 in xs:
                r = analyse(Y, int(x0), Mcap)
                rows.append(r)
                print(f"Y={Y:.0e} x0={x0:>7} l={r['l']:>5} minnorm={r['minnorm']:.3e} "
                      f"M_first={r['M_first']:>6} M_stable={r['M_stable']:>6} cens={r['censored']}",
                      flush=True)
        json.dump(rows, open("main.json", "w"))
    elif mode == "eps":
        for Y, x0 in [(10 ** 8, 6352), (10 ** 8, 9586), (10 ** 10, 20049), (10 ** 10, 75255), (10 ** 12, 62288), (10 ** 12, 210915)]:
            r = eps_break(Y, x0, Mcap, rng)
            rows.append(r)
            print(r, flush=True)
        json.dump(rows, open("eps.json", "w"))
    elif mode == "heldout":
        Y = 10 ** 13
        xs = np.unique(np.round(np.exp(rng.uniform(np.log(6.0e5), np.log(8.0e5), 12))).astype(np.int64))
        for x0 in xs:
            r = analyse(Y, int(x0), Mcap)
            rows.append(r)
            print(f"HELD OUT Y=1e13 x0={x0:>8} l={r['l']:>5} minnorm={r['minnorm']:.3e} "
                  f"M_first={r['M_first']:>6} cens={r['censored']}", flush=True)
        json.dump(rows, open("heldout.json", "w"))
