import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pl, numpy as np
d = pl.block(10**10)
nar = d['narrow']
print('npass        ', d['npass'])
print('narrow       ', int(nar.sum()))
print('narrow net   ', repr(d['B'][nar].sum()))
print('narrow sum|B|', repr(np.abs(d['B'][nar]).sum()))
print('all  sum|B|  ', repr(np.abs(d['B']).sum()))
print('narrow rms   ', repr(float(np.sqrt((d['B'][nar]**2).mean()))))
u, pid, xs = pl.narrow_u(d)
print('|N|          ', len(u), ' X =', d['X'])
