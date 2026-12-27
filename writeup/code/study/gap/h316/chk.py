import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, kl
from fractions import Fraction as F

print('=== C1: does K\'\'\' + faithfulness imply Theorem N?  exact rationals ===')
# per octave: sum_{m~M}|T_m|/(pi m) <= (1/(pi M)) sqrt((M/2) * C M |N| Y^eps)
#           = (1/pi) sqrt(C/2) sqrt(|N|) Y^(eps/2);  |N| ~ Y^(1/2)
# exponent: 1/4 + eps/2 ; times log Y octaves; need < 1/3
for num, den in ((1,6),(1,12),(1,5),(1,7)):
    eps = F(num, den); expo = F(1,4) + eps/2
    print('  eps = %-5s -> exponent %-7s  %s 1/3   => %s'
          % (eps, expo, '<' if expo < F(1,3) else '>=', 'OK' if expo < F(1,3) else 'FAILS'))
thr = 2*(F(1,3)-F(1,4)); print('  threshold: eps < 2*(1/3-1/4) =', thr, '=', float(thr))
print('  (K\'\' threshold per 356 is 1/6:', thr == F(1,6), ')')

print('\n=== C2: the M > |N| range is free (closes 355\'s M_0 defect) ===')
# OD(M) <= sum D_M^+ ~ |N|^2  (Prop SC, 358) => R(M) <= 1 + |N|/M
for r in (1, 2, 4, 8):
    print('  M = %d|N| : R(M) <= 1 + 1/%d = %.4f ; per-octave contribution to W'
          '  <= (1/pi) sqrt(|N|(1/2 + 1/(2*%d))) = %.4f sqrt(|N|)' % (r, r, 1+1/r, r, (1/np.pi)*np.sqrt(0.5+0.5/r)))
print('  => octaves with M >= |N| contribute O(Y^(1/4)) each unconditionally.')

print('\n=== P7: cumulative R(M) for M in [|N|, 4|N|] ===')
out7 = {}
for Y in (10**6, 10**7):
    P = kl.prep(Y); n = P['N']
    ms = np.arange(1, 4*n+1)
    t2 = kl.harm_T(P, ms, chunk=256)
    cum = np.cumsum(t2)
    row = {}
    for r in (1.0, 1.5, 2.0, 3.0, 4.0):
        M = int(r*n); row['%gN' % r] = float(cum[M-1]/(M*n))
    out7[str(Y)] = dict(N=int(n), R=row)
    print('  Y=%-9g |N|=%-6d ' % (Y, n) + '  '.join('R(%s)=%.4f' % (k, v) for k, v in row.items()))

print('\n=== independence: r_E vs r_T + r_Gb across every row ===')
dat = json.load(open('oct.json')); dat.update(json.load(open('big.json')))
rat = []
for Y, d in sorted(dat.items(), key=lambda kv: int(kv[0])):
    for row in d['rows']:
        if row['a'] < 32: continue
        pred = row['rT'] + row['rGb']
        rat.append(row['rE']/pred)
rat = np.array(rat)
print('  r_E / (r_T + r_Gb) over %d octave-rows with M>=32:  median %.4f  mean %.4f  min %.4f  max %.4f'
      % (len(rat), np.median(rat), rat.mean(), rat.min(), rat.max()))
json.dump(dict(eps_threshold=str(thr), P7=out7, indep=dict(n=len(rat), median=float(np.median(rat)),
          mean=float(rat.mean()), min=float(rat.min()), max=float(rat.max()))), open('chk.json','w'), indent=1)
