"""h233 item 2-3: which bracket law the bulk obeys, and where w = 1/2."""
import json, math
import numpy as np
G = '/home/bas/praime/writeup/code/study/gap/'
M = json.load(open('meas.json'))
pop = {k: json.load(open(G+'h226/f1e%d.json' % k)) for k in (10, 11, 12, 13)}
h11 = json.load(open('h1e11.json'))

print('bulk bracket: which power of k_b?')
print('%-6s %9s %8s %9s %9s' % ('Y', 'Bk_b', 'k_b', 'Bk*k_b', 'Bk*sqrt(k)'))
rows = []
for k in (10, 12, 13):
    p = pop[k]; m = M[str(k)]
    Bkb = m['Bkb']; kb = p['Kb']
    rows.append((k, Bkb, kb))
    print('1e%-4d %9.4f %8.3f %9.4f %9.4f' % (k, Bkb, kb, Bkb*kb, Bkb*math.sqrt(kb)))
a = np.array([r[1]*r[2] for r in rows]); b = np.array([r[1]*math.sqrt(r[2]) for r in rows])
print('  spread of Bk*k_b    : %.1f %%   (rise %.2fx)' % (100*a.std()/a.mean(), a[-1]/a[0]))
print('  spread of Bk*sqrt(k): %.1f %%   (rise %.2fx)  <- flat' % (100*b.std()/b.mean(), b[-1]/b[0]))
# exponent of Bk_b against k_b
x = np.log10([r[2] for r in rows]); y = np.log10([r[1] for r in rows])
print('  d log Bk_b / d log k_b = %+.3f  (derived -1 (Raabe), measured favours -1/2)' % np.polyfit(x, y, 1)[0])

print()
print('fragment bracket against the derived 1 + 6*l/(pi^2 k0^2) * S:')
print('%-6s %9s %9s %9s' % ('Y', 'Bk_f', 'l_f', '(Bk_f-1)/l_f'))
for k in (10, 12, 13):
    p = pop[k]; m = M[str(k)]
    print('1e%-4d %9.4f %9.3f %9.5f' % (k, m['Bkf'], p['Lf'], (m['Bkf']-1)/p['Lf']))
c = [ (M[str(k)]['Bkf']-1)/pop[k]['Lf'] for k in (10,12,13) ]
print('  implied S*<1/k0^2> = pi^2/6 * that = %s  (mean %.4f, spread %.1f %%)'
      % (['%.4f' % (math.pi**2/6*v) for v in c], np.mean([math.pi**2/6*v for v in c]),
         100*np.std(c)/np.mean(c)))

print()
print('where is w = 1/2?   ratio R = (1-w)/w = Q_b/Q_f')
R13 = M['13']['Qb']/M['13']['Qf']
for name, rate in (('measured trend (1e10-1e13)', 0.0977),
                   ('calibrated asymptotic  Y^(-1/6)', 1/6),
                   ('full Raabe bulk        Y^(-1/4)', 1/4)):
    k50 = 13 + math.log10(R13)/rate
    print('  %-34s R(1e13)=%.3f  ->  w=1/2 at Y = 1e%.1f' % (name, R13, k50))

print()
print('held-out 1e11 against the measured trend and h226:')
print('  w(1e11) = %.4f +- %.4f ; h226 Nf=%.2f vs mine %.2f ; Lf=%.2f vs %.2f'
      % (h11['w'], h11['w_se'], pop[11]['Nf'], h11['nf'], pop[11]['Lf'], h11['lf']))
ws = [(10, M['10']['w']), (11, h11['w']), (12, M['12']['w']), (13, M['13']['w'])]
sl = np.polyfit([v[0] for v in ws], np.log10([v[1] for v in ws]), 1)[0]
print('  w over four scales: %s ; d log10 w / d log10 Y = %+.4f'
      % (', '.join('%.4f' % v[1] for v in ws), sl))

print()
print('what T^2 -> 0 would give (sizes, not logic):')
for k in (10, 12, 13):
    m = M[str(k)]; mu = 0.48 * (10.0**k)**(1/3.)
    Qtot = m['Qf'] + m['Qb']
    print('  1e%-3d sqrt(Q)/mu = %.5f   T^2 = %.4f   rms(S)/mu = %.5f'
          % (k, math.sqrt(Qtot)/mu, m['T2'], math.sqrt(m['T2']*Qtot)/mu))
