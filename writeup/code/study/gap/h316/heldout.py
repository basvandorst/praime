import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, oct as O
rng = np.random.default_rng(316)
while True:
    Y = int(rng.integers(10**11, 2*10**11))
    r = math.isqrt(Y)
    if r*r != Y: break
x0 = math.isqrt(Y); c = Y - x0*x0
print('held-out Y = %d   (c = %d, c/x0 = %.4f, 0.85 Y^(1/6) = %.1f)' % (Y, c, c/x0, 0.85*Y**(1/6)))
octs = [1,2,4,8,16,32,64,128,256,512,1024,2048,4096]
res = O.sweep(Y, octs)
res['c_over_x0'] = c/x0
json.dump({str(Y): res}, open('heldout.json','w'), indent=1)
rows = {r['a']: r for r in res['rows']}
k = rows[1024]
print('\nH1 r_E/(r_T+r_Gb) = %.4f' % (k['rE']/(k['rT']+k['rGb'])))
print('H2 |corr|         = %.4f' % abs(k['corr']))
print('H3 r_T            = %.4f' % k['rT'])
print('H4 r_Gb           = %.4f' % k['rGb'])
am = max(res['rows'], key=lambda r: r['ratio'])
print('H5 argmax ratio at octave (%d,%d] = %.3f ; threshold %.1f -> %s'
      % (am['a'], 2*am['a'], am['ratio'], res['thr'], 'BELOW' if am['a']+1 <= res['thr'] else 'ABOVE'))
