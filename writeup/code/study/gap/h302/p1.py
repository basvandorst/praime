"""P1: (a) passlib reproduces h180's figures; (b) my x-level code reproduces passlib."""
import sys, os, json, numpy as np
_D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_D, '..', 'h280'))
sys.path.insert(0, _D)
from passlib import block_passages
from xlevel import xlevel

Y = 10**10
d = block_passages(Y, 1.0)
nar = d['narrow']
pl = dict(npass=int(d['npass']), narrow=int(nar.sum()),
          narrow_net=float(d['B'][nar].sum()), sumabsB=float(np.abs(d['B']).sum()),
          rms=float(np.sqrt((d['B']**2).mean())),
          resolved_net=float(d['B'][~nar].sum()),
          resolved_sumabsB=float(np.abs(d['B'][~nar]).sum()),
          Ctilt=float(d['B'].sum()))
print('passlib :', json.dumps(pl, indent=1))
pub = dict(npass=961, narrow=956, Ctilt=-91.0957, narrow_net=-17.4197,
           sumabsB=636.5298, rms=1.038876, resolved_net=-73.6760, resolved_sumabsB=150.3061)
hits = {kk: (abs(pl[kk]-pub[kk]) < 5e-4 if isinstance(pub[kk], float) else pl[kk] == pub[kk])
        for kk in pub}
print('P1(a) matches:', sum(hits.values()), 'of 8 ->', hits)

e = xlevel(Y, 1.0)
mine = dict(npass=e['npass'], narrow=int(e['narrow_pass'].sum()),
            narrow_net=float(e['B'][e['narrow_pass']].sum()),
            sumabsB=float(np.abs(e['B']).sum()))
print('mine    :', json.dumps(mine, indent=1))
ok = (mine['npass'] == pl['npass'] and mine['narrow'] == pl['narrow']
      and abs(mine['narrow_net']-pl['narrow_net']) < 1e-9
      and abs(mine['sumabsB']-pl['sumabsB']) < 1e-9)
print('P1(b) exact match to passlib:', ok)
print('narrow x count |N| =', e['nN'], ' block X =', e['X'])
json.dump(dict(passlib=pl, published=pub, hits={k: bool(v) for k, v in hits.items()},
               mine=mine, p1b=bool(ok), nN=e['nN']), open('p1.json', 'w'), indent=1)
