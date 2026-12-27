"""Is the per-prime coefficient sequence the multiplicative density c_p = -kappa/p?

Fits kappa by weighted least squares to the per-prime coefficients already
estimated in ext.py (no recomputation of c_d), reports chi^2/dof against the
1/p law and against the alternatives 1/(p-1), 1/p^2, and reports what the law
implies for the prime level (the empty product, i.e. the regression constant).
"""
import sys, json, math
import numpy as np

LAWS = {'1/p': lambda p: 1.0 / p,
        '1/(p-1)': lambda p: 1.0 / (p - 1),
        '1/p^2': lambda p: 1.0 / p ** 2,
        'const': lambda p: 1.0}


def fit(ps, co, se, f):
    w = 1.0 / np.array(se) ** 2
    g = np.array([f(p) for p in ps])
    k = -(w * g * np.array(co)).sum() / (w * g * g).sum()
    pred = -k * g
    chi2 = (w * (np.array(co) - pred) ** 2).sum()
    return k, chi2, len(ps) - 1, pred


if __name__ == '__main__':
    for fn in sys.argv[1:]:
        J = json.load(open(fn))
        for Y, o in J.items():
            for tag in ('W357',):
                for dt in ('med', 'quad'):
                    b = o[tag][dt]
                    names = b['per_prime_names']
                    ps = b['primes_used']
                    co = [b['per_prime_coef'][names.index(f'p{p}')] for p in ps]
                    se = [b['per_prime_se'][names.index(f'p{p}')] for p in ps]
                    const = b['per_prime_coef'][0]
                    print(f"\nY={Y} [{tag}/{dt}] const={const:+.5f} "
                          f"prime_mean={b['prime_mean']:+.5f} "
                          f"nprime={b['n_prime']} ncomp={b['n_comp']}")
                    print("   p      coef        se      " +
                          "  ".join(f"{k:>10s}" for k in LAWS))
                    fits = {k: fit(ps, co, se, f) for k, f in LAWS.items()}
                    for i, p in enumerate(ps):
                        row = "  ".join(f"{fits[k][3][i]:+10.5f}" for k in LAWS)
                        print(f"  {p:3d} {co[i]:+10.5f} {se[i]:9.5f}  {row}")
                    for k in LAWS:
                        kap, chi2, dof, _ = fits[k]
                        print(f"   {k:8s} kappa={kap:+.5f} chi2={chi2:7.2f} "
                              f"dof={dof} chi2/dof={chi2/dof:6.2f}")
