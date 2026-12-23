"""Rule 2 for b >= 1:  T_{a,b} = poly + (L^{b+1} - L) * Endo_motive(a-b+2) + (1 - L) * [ sum_{w even, 8 <= w <= a+b-2} S[G0(2), w]new  +  S[1, a+b] ]  - Siegel^{s[5,1]}_{(a-b,b+3)}.
Checks polynomiality of the remainder (degree <= b+3), exact on all primes."""
import sys, json, glob, re
from sympy import Rational, Matrix
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
import w1_theory as W
from rule_test import endo_motive, is_poly
qs = W.qs
sieg = {}
for fn in glob.glob('/tmp/claude-1000/s/687288074341/scratchpad/dl_vdg/L2_j*_k*.json'):
    m = re.search(r'L2_j(\d+)_k(\d+)', fn); j, k = int(m.group(1)), int(m.group(2))
    try: entries = json.load(open(fn))
    except Exception: continue
    for e in entries:
        if e['character'].replace(' ', '') == '5,1' and e.get('traces'): sieg[(j, k)] = {int(t['q']): int(t['value']) for t in e['traces']}
def rule2_remainder(a, b):
    m = W.branching(a, b); y = {}
    for q in qs:
        T = Rational(int(W.Es['%d,%d' % (a, b)][str(q)]), q * (q - 1)) + W.product_locus(a, b, q, m) - W.eis(a, b, q) - W.endo(a, b, q) - W.lifts(a, b, q)
        extra = sum(W.tnew(w, 2, q) for w in range(8, a + b - 1, 2)) + W.tnew(a + b, 1, q)
        sg = sieg.get((a - b, b + 3), {}).get(q, 0)
        y[q] = T - (q**(b + 1) - q) * endo_motive(a, b, q) - (1 - q) * extra + sg
    return y
if __name__ == '__main__':
    for key in sys.argv[1:]:
        a, b = map(int, key.split(','))
        ok, co = is_poly(rule2_remainder(a, b), b + 3)
        print('(%d,%d): rule-2 remainder polynomial? %s  %s  [Siegel subtracted: %s]' % (a, b, ok, co if ok else '-', (a - b, b + 3) in sieg), flush=True)
