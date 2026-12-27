import json, math
import numpy as np
CP = 0.692543 * math.log(2)
d20 = json.load(open('w20.json')); ho = json.load(open('heldout.json'))
C = 0.6673
print('%-8s %6s %9s %9s %9s %9s %8s' % ('run','nY','k_b','B_b','B*sqrt(k)','se(B*sk)','vs 0.667'))
rows = []
for src, labs in ((d20, ('1e8','1e9','1e10','1e11','1e12')), (ho, ('1e13','rand11','rand12'))):
    for lab in labs:
        a = src[lab]; k = a['Kb']['v']; B = a['Bkb']['v']; se = a['Bkb']['se']
        c = B * math.sqrt(k); cse = se * math.sqrt(k)
        rows.append((lab, k, B))
        print('%-8s %6d %9.3f %9.5f %9.4f %9.4f %+7.1f %%'
              % (lab, a['nY'], k, B, c, cse, 100 * (c / C - 1)))
x = np.log10([r[1] for r in rows]); y = np.log10([r[2] for r in rows])
s, i = np.polyfit(x, y, 1)
res = y - (s * x + i)
print('\nall 8 runs (k_b 6.5..43.1, incl. held out + 2 random Y): slope %+.4f  rms resid %.4f dex (%.1f %%)'
      % (s, res.std(ddof=1), 100 * (10 ** res.std(ddof=1) - 1)))
# product bound at held-out scales
print('\nproduct bound at the held-out runs:')
for lab in ('1e13','rand11','rand12'):
    a = ho[lab]; Yc = a['Yc']; mu = CP * Yc ** (1/3)
    prod = a['Nf']['v'] * a['Lf']['v']; bd = 2 * a['share_f']['v'] * mu
    print('  %-8s N_f*l_f = %9.1f   2*M_f = %9.1f   ratio %.3f   holds=%s'
          % (lab, prod, bd, prod / bd, prod >= bd))
json.dump({'slope_all': float(s), 'rms_dex': float(res.std(ddof=1))}, open('final.json','w'), indent=1)
