# Exponent bookkeeping for the Farey route. X = Y^(1/3+eta), K0 ~ Y^eta, rho ~ Y^(-eta).
from fractions import Fraction as Fr
import json
def rel_error_exp(k, l, eta):
    # max|S| over |r| <= K0/eps (range (i), R=0): (F/X)^k X^l with F/X = r Y/X^2 ~ Y^(eta + 1 - 2/3 - 2 eta) = Y^(1/3 - eta)
    FX = Fr(1,3) - eta
    X = Fr(1,3) + eta
    S = k*FX + l*X
    L1 = eta           # K0
    main = Fr(1,3)
    return L1 + S - main   # exponent of relative error (eps powers aside)
def rng(k, l):
    # solve L1 + S - 1/3 = 0 for eta
    # L1 + k(1/3 - eta) + l(1/3 + eta) - 1/3 = 0 -> eta(1 - k + l) = 1/3 - k/3 - l/3 -> eta = (1 - k - l)/(3(1 - k + l))
    return (1 - k - l)/(3*(1 - k + l))
pairs = {'vdC (1/6,2/3)': (Fr(1,6), Fr(2,3)), 'Bourgain (13/84,55/84)': (Fr(13,84), Fr(55,84)), 'conjectural (0,1/2)': (Fr(0), Fr(1,2))}
out = {}
for name, (k, l) in pairs.items():
    e = rng(k, l)
    out[name] = dict(eta_max=str(e), eta_float=float(e), band_share=float(6*e), X_exponent=float(Fr(1,3)+e))
    print(name, 'eta <', e, '=', float(e), ' X <= Y^', float(Fr(1,3)+e), ' band share', float(6*e))
# range (ii) check at eta: F/X = R Y/X^3 with R <= K0^2 -> Y^(2 eta + 1 - 1 - 3 eta) = Y^(-eta): smaller than range (i)'s Y^(1/3 - eta): dominated.
# Theorem K discrepancy route for comparison: 17 eta/14 - 1/42 = 0 -> eta = 1/51
print('Theorem K (Bound A + Lemma D):', Fr(14, 17*42))
# optimised eps for vdC: rel error = eps + eps^(-3/2) Y^(3 eta/2 - 1/18): eps = Y^(-(1/18 - 3eta/2)/(5/2))
eta = Fr(1,27); print('delta\' at eta=0 :', Fr(1,18)/Fr(5,2), ' general: 1/45 - 3 eta/5')
json.dump(out, open('ranges.json','w'), indent=1)
