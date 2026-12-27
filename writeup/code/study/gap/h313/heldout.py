import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pl, numpy as np, json, math
from main import DM, pair_stats, direct
from oct import octave
rng = np.random.default_rng(20261227)
Y = int(rng.integers(10**9, 4*10**9))
x0 = math.isqrt(Y); c = Y - x0*x0; g = min(c % x0, x0 - c % x0) if x0 else 0
print('held-out Y =', Y, ' c/x0 = %.4f'%(c/x0), ' g/x0 = %.4f'%(g/x0))
d = pl.block(Y); u, pid, xs = pl.narrow_u(d); N = len(u); M = 1000
A, Sp, S = pair_stats(u, M); lhs = direct(u, M)
rec = dict(Y=Y, c_over_x0=c/x0, g_over_x0=g/x0, N=N, M=M,
           rel_ident=abs(lhs-(S+M*N))/lhs, R=lhs/(M*N), OD_c=S/(M*N),
           A_over_N2=A/N**2, rho_plus=Sp/A, C=A/abs(S), Lplus=Sp/(M*N),
           Lplus_over_NM=(Sp/(M*N))/(N/M))
o = octave(Y, 1024, 2048); rec.update(rT=o['rT'], rG=o['rG'], rE=o['rE'], nruns=o['nruns'])
print('  ident rel %.2e  R=%.4f  rho+=%.4f  C=%.1f  Lplus=%.2f (=%.3f of |N|/M)'
      %(rec['rel_ident'], rec['R'], rec['rho_plus'], rec['C'], rec['Lplus'], rec['Lplus_over_NM']))
print('  rT=%.4f  rG=%.4f  rE=%.4f   A/|N|^2=%.4f (derived %.4f)'
      %(rec['rT'], rec['rG'], rec['rE'], rec['A_over_N2'], (2/math.pi**2)*math.log(4*M/math.pi)+0.74))
json.dump(rec, open('heldout.json','w'), indent=1)
