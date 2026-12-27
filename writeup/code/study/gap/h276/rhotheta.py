"""h276 item 2: rho = l_f/k_f and theta = N_f l_f/(layer columns) over h226's seven scales."""
import json, math
import numpy as np
from sympy import totient
G = '/home/bas/praime/writeup/code/study/gap/'
KS = (7, 8, 9, 10, 11, 12, 13)
pop = {k: json.load(open(G + 'h226/f1e%d.json' % k)) for k in KS}

print('rho = Lf/Kf  (section 269: "rho rising 0.290 -> 0.374")')
print('%-6s %9s %9s %9s %10s' % ('Y', 'Lf', 'Kf', 'rho', 'se(rho)'))
rho = []
for k in KS:
    p = pop[k]
    r = p['Lf'] / p['Kf']
    se = r * math.hypot(p['Lf_se'] / p['Lf'], p['Kf_se'] / p['Kf'])
    rho.append(r)
    print('1e%-4d %9.4f %9.4f %9.4f %10.4f' % (k, p['Lf'], p['Kf'], r, se))
print('  monotone nondecreasing:', all(rho[i + 1] >= rho[i] for i in range(len(rho) - 1)),
      ' endpoints %.4f -> %.4f' % (rho[0], rho[-1]))
print('  increments:', ' '.join('%+.4f' % (rho[i + 1] - rho[i]) for i in range(len(rho) - 1)))

# theta: layer = int 2g * (g^(1/3)/(2g)) * sum_{k<=k1} phi(k)/k dx   (section 269's formula)
print('\ntheta = N_f*l_f / (layer columns)   (section 269: "rising 0.135 -> 0.253")')
print('%-6s %12s %12s %9s' % ('Y', 'N_f*l_f', 'layer', 'theta'))
th = []
for k in KS:
    p = pop[k]; Yc = p['Yc']; X = int(p['X'])
    x = np.linspace(X + 1, 2 * X, 4001)
    g = Yc / x ** 3
    k1 = 0.44 * g ** (-1 / 6)
    S1 = np.array([sum(float(totient(j)) / j for j in range(1, int(v) + 1)) for v in k1])
    layer = np.trapezoid(2 * g * (g ** (1 / 3) / (2 * g)) * S1, x)
    t = p['Nf'] * p['Lf'] / layer
    th.append(t)
    print('1e%-4d %12.2f %12.2f %9.4f' % (k, p['Nf'] * p['Lf'], layer, t))
print('  monotone nondecreasing:', all(th[i + 1] >= th[i] for i in range(len(th) - 1)),
      ' endpoints %.4f -> %.4f' % (th[0], th[-1]))
json.dump({'ks': KS, 'rho': rho, 'theta': th}, open('rhotheta.json', 'w'), indent=1)
