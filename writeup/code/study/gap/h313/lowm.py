import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json
from oct import octave
out={}
for Y in (10**8, 10**10):
    for (a,b) in ((1,2),(2,4),(4,8),(16,32),(128,256)):
        r = octave(Y,a,b)
        out['%d_%d_%d'%(Y,a,b)] = r
        print('Y=%-9g m in (%4d,%4d]  rT=%9.4f  rG=%11.4f  rE=%11.4f   rG/rT=%8.2f'
              %(Y,a,b,r['rT'],r['rG'],r['rE'],r['rG']/r['rT']))
json.dump(out,open('lowm.json','w'),indent=1)
