import json, numpy as np
from theory import per_piece, band_total, expo_L, m_exp
r=json.load(open('theory.json'))
rows=[x for x in r['identity'] if abs(x['dev'])>1e-6]
print('identity rows deviating (d, theta, total, dev, a):')
for x in rows[:12]: print('  ', x['d'], x['theta'], x['total'], x['dev'], x['a'])
print('  n deviating =', len(rows), 'of', len(r['identity']), ' max dev', r['identity_max_dev'],
      ' max POSITIVE dev', max(x['dev'] for x in r['identity']))
print()
for d in (3,4,6):
    print('d=%d  eta sweep:'%d, [(e, band_total(d,e,True)['total']) for e in (0.0,0.1,0.2,0.3,0.5,0.8)])
