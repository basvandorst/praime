import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xl import xlevel
d = xlevel(10**10)
nar = d['narrow_pass']
got = dict(npass=d['npass'], narrow=int(nar.sum()),
           narrow_net=float(d['B'][nar].sum()),
           sum_absB_all=float(abs(d['B']).sum()),
           sum_absB_narrow=float(abs(d['B'][nar]).sum()),
           rms_narrow=float((d['B'][nar]**2).mean()**0.5))
pub = dict(npass=961, narrow=956, narrow_net=-17.41970046697554,
           sum_absB_all=786.8358777512076, sum_absB_narrow=636.5297847669748,
           rms_narrow=1.038876)
ok = (got['npass'] == pub['npass'] and got['narrow'] == pub['narrow']
      and abs(got['narrow_net'] - pub['narrow_net']) < 1e-9
      and abs(got['sum_absB_all'] - pub['sum_absB_all']) < 1e-6
      and abs(got['sum_absB_narrow'] - pub['sum_absB_narrow']) < 1e-6
      and abs(got['rms_narrow'] - pub['rms_narrow']) < 1e-5)
out = dict(got=got, published=pub, ok=bool(ok))
print(json.dumps(out, indent=1))
json.dump(out, open('valid.json', 'w'), indent=1)
