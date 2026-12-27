import json, math
from unit import law_table, fit, Machine
Ns=[8,16,24,32,48,64,96,128,192,256,384,512,600]
rows=law_table(Ns)
for r in rows:
    print("N=%4d exact=%s ops=%4d bound=%7.1f maxbits=%9d bits/N^2=%.3f"%(
        r['N'],r['exact'],r['ops'],r['opbound'],r['maxbits'],r['ratio']))
print("P1 failures:",sum(0 if r['exact'] else 1 for r in rows))
print("P2 ops<=bound violations:",sum(1 for r in rows if r['ops']>r['opbound']))
print("fit ops vs log N (exponent):",round(fit([math.log(r['N']) for r in rows],[r['ops'] for r in rows]),4))
print("fit maxbits vs N (exponent):",round(fit([r['N'] for r in rows],[r['maxbits'] for r in rows]),4))
print("bits/N^2 range: %.3f .. %.3f"%(min(r['ratio'] for r in rows),max(r['ratio'] for r in rows)))
json.dump(rows,open('law.json','w'),indent=1)
