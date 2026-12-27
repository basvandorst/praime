"""h247 / idea 22, steps 3-4: is there joint (m,t) cancellation to exploit?

Piece construction identical to h243 (section 286) so the numbers are comparable:
P(t) = N_t/D, N_t = Y(x0^2 - x0 t + t^2), D = x0^3, l = round((x0^4/Y)^(1/3)).

Measured per piece, at M = max(1, round(l/5)) (h243's M_stable law):
  inner_m = sum_t e(m u_t)                       (u_t = (N_t mod D)/D, exact residues)
  Psi_M   = -(1/pi) sum_{m<=M} Im(inner_m)/m     (truncated sawtooth sum)
  T_M     = sum_t sum_{m<=M} m^(-1) e(m u_t)     (SAME object, summed t-outer: C2 check)
  bound_M = sum_{m<=M} |inner_m|/(pi m)          (triangle inequality in m)
  R       = |Psi_M| / bound_M                    (how much joint cancellation there is)
  gauss   = median_m |inner_m|/sqrt(l)
Usage: mine.py main | heldout
"""
import json, sys
import numpy as np

PI = np.pi


def piece(Y, x0):
    l = int(round((x0 ** 4 / Y) ** (1.0 / 3.0)))
    D = x0 ** 3
    N = [Y * (x0 * x0 - x0 * t + t * t) for t in range(l)]
    res = np.array([n % D for n in N], dtype=float)
    u = res / float(D)
    S = sum(n // D for n in N)
    Psi = float(sum(n % D for n in N)) / float(D) - 0.5 * l
    n_int = sum(1 for n in N if n % D == 0)
    return dict(l=l, u=u, S=S, Psi=Psi, n_int=n_int)


def measure(Y, x0):
    p = piece(Y, x0)
    u, l = p["u"], p["l"]
    M = max(1, int(round(l / 5.0)))
    tw = 2.0 * PI * u

    # harmonic-by-harmonic (m-outer)
    inner = np.empty(M, dtype=complex)
    for m in range(1, M + 1):
        ph = m * tw
        inner[m - 1] = np.cos(ph).sum() + 1j * np.sin(ph).sum()
    ms = np.arange(1, M + 1, dtype=float)
    PsiM = -(1.0 / PI) * float(np.sum(inner.imag / ms))
    bound = float(np.sum(np.abs(inner) / (PI * ms)))

    # the same double sum, t-outer: T_M = sum_t sum_m m^-1 e(m u_t)   (C2)
    T = 0.0 + 0.0j
    for tt in range(l):
        ph = ms * tw[tt]
        T += np.sum((np.cos(ph) + 1j * np.sin(ph)) / ms)
    PsiM_from_T = -(1.0 / PI) * float(T.imag)

    absin = np.abs(inner)
    return dict(Y=float(Y), x0=int(x0), l=l, M=M, S=int(p["S"]), n_int=int(p["n_int"]),
                Psi=p["Psi"], PsiM=PsiM, PsiM_from_T=PsiM_from_T,
                c2_err=abs(PsiM - PsiM_from_T),
                bound=bound, R=abs(PsiM) / bound,
                gauss_med=float(np.median(absin) / np.sqrt(l)),
                gauss_max=float(absin.max() / np.sqrt(l)),
                gauss_min=float(absin.min() / np.sqrt(l)),
                Psi_over_sqrtl=p["Psi"] / np.sqrt(l))


def main(tag):
    if tag == "main":
        scales = [(10 ** 8, [6000, 8000, 10000, 13000, 16000]),
                  (10 ** 10, [60000, 80000, 100000, 130000, 160000]),
                  (10 ** 12, [600000, 800000, 1000000, 1300000, 1600000])]
    elif tag == "ctrl":
        import random
        random.seed(22)
        scales = []
        for Y, lo, hi in [(10 ** 10, 60000, 160000), (10 ** 12, 600000, 1600000)]:
            scales.append((Y, [random.randrange(lo, hi) | 1 for _ in range(5)]))
    else:
        scales = [(10 ** 13, [2000000, 3160000, 4000000])]
    out = []
    for Y, xs in scales:
        for x0 in xs:
            r = measure(Y, x0)
            out.append(r)
            print("Y=%.0e x0=%d l=%d M=%d  R=%.4f  gauss_med=%.3f  c2=%.2e  n_int=%d"
                  % (r["Y"], r["x0"], r["l"], r["M"], r["R"], r["gauss_med"],
                     r["c2_err"], r["n_int"]))
    json.dump(out, open("%s.json" % tag, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "main")
