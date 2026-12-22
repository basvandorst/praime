"""Round 197: print the markdown tables of ECHOCLASS_22DEC.md from r197.json (every number in the note comes from here)."""
import os, json, math
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, '..', '..', 'data', 'study', 'r197.json')))
names = {'zeta': r'$\zeta$', 'q3_j1': r'$\chi_{-3}$', 'q4_j1': r'$\chi_{-4}$', 'q5_j1': r'$\chi_5^{(i)}$', 'q5_j2': r'$(\cdot/5)$',
         'q7_j1': r'$\chi_7^{(6)}$', 'q7_j2': r'$\chi_7^{(3)}$', 'q7_j3': r'$\chi_{-7}$'}
print('| character | $C_\\chi$ | fit | $a$ | $\\hat A$ | P2 | P1 $= \\mathrm{Re}\\,J_\\chi(a)$ | $\\hat C/X$ | P2 | P1 | $\\hat r$ | P1 $r$ | rules |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
for lab, nm in names.items():
    r = R['echo'][lab]
    for a in (2, 3):
        d = r['a%d' % a]
        print('| %s | %.4f | %.3f | %d | %+.4f | %+.4f | %+.4f | %+.4f | %+.4f | %+.4f | %+.3f | %+.3f | %s %s |' % (
            nm if a == 2 else '', r['C_closed'], r['rms_(E - E_H)/sqrt(x)'], a, d['A_meas'], d['A_P2'], d['A_P1_J'],
            d['C_meas'], d['C_P2'], d['C_P1'], d['r_meas'], d['r_P1'], 'A ok' if d['A_pass'] else 'A FAIL', 'C ok' if d['C_pass'] else 'C FAIL'))
print()
print('| set | classes | within / HL (51 windows) | lag 1 | lag 2 | lag 3 | lag 4 | lag 5 | lag 6 | lag 7 | lag 8 | ratio 2 | ratio 3 |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
for n in ('prime210', 'twin210', 'twin2310'):
    c = R['classes'][n]; w = c['within']
    row = '| %s | %d | %.3f $\\pm$ %.3f | ' % (n, c['classes'], w['pooled_ratio'], w['se_scatter'])
    for l in range(1, 9):
        d = c['lag'][str(l)]
        row += '%+.4f $\\pm$ %.4f (HL %+.4f, $z$ %+.1f) | ' % (d['meas'], d['se'], d['hl'], d['z'])
    for a in (2, 3):
        d = c['ratio'][str(a)]
        row += '%+.4f $\\pm$ %.4f (HL %+.4f, $z$ %+.1f; uniform %+.4f $\\pm$ %.4f, HL %+.4f) | ' % (
            d['meas_w'], d['se_w'], d['hl_w'], d['z_w'], d['meas_uniform'], d['se_uniform'], d['hl_uniform'])
    print(row)
i = R['inheritance']
print('\ninheritance: beta = %.4f +- %.4f, beta0 = %.4f, own %.4f partner %.4f, corr %.3f; lag slope %.4f +- %.4f vs beta^2 %.4f; rms prime %.4f twin %.4f' % (
    i['beta'], i['se'], i['beta0'], i['beta_own_class'], i['beta_partner_class'], i['corr_twin_vs_s'], i['lag_slope_twin_resid_on_prime_s'], i['lag_slope_se'], i['beta_sq'], i['rms_prime_s_product'], i['rms_twin_resid']))
print('pi =', R['pi_5.2e10'], 'twins =', R['twins_5.2e10'], 'psi(1e10)-1e10 = %.1f' % (R['psi_check']['psi(1e10)'] - 1e10))
# sign rule
signs = [('zeta', 2), ('q3_j1', 2), ('q7_j3', 2), ('q4_j1', 3), ('q5_j2', 3), ('q7_j3', 3)]
print('sign rule:', [(l, a, '+' if R['echo'][l]['a%d' % a]['C_meas'] > 0 else '-', '+' if R['echo'][l]['a%d' % a]['kink'] > 0 else '-') for l, a in signs])
