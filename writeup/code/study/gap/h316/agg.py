import json, numpy as np
d = json.load(open('oct.json')); d.update(json.load(open('big.json'))); d.update(json.load(open('heldout.json')))
rows=[]
for Y,v in sorted(d.items(), key=lambda kv:int(kv[0])):
    for r in v['rows']:
        if r['a']>=32: rows.append((int(Y),r))
rat=np.array([r['rE']/(r['rT']+r['rGb']) for _,r in rows])
cross=np.array([r['rT']+r['rGb']-r['rE'] for _,r in rows])
norm=np.array([r['rT']+r['rGb'] for _,r in rows])
print('r_E/(r_T+r_Gb) over %d octave-rows, five Y:  median %.4f  mean %.4f +- %.4f (s.e.)  range %.4f-%.4f'
      %(len(rat),np.median(rat),rat.mean(),rat.std(ddof=1)/np.sqrt(len(rat)),rat.min(),rat.max()))
f=cross/norm
print('cross term 2Re<T,G>/(r_T+r_Gb):  mean %+.4f +- %.4f  => %.1f s.e. from zero'
      %(f.mean(),f.std(ddof=1)/np.sqrt(len(f)),abs(f.mean())/(f.std(ddof=1)/np.sqrt(len(f)))))
# per-Y
for Y in sorted(set(y for y,_ in rows)):
    s=np.array([r['rE']/(r['rT']+r['rGb']) for y,r in rows if y==Y])
    print('   Y=%-13g median %.4f  (n=%d)'%(Y,np.median(s),len(s)))
# both at the floor at large m?
print('\nr_T and r_Gb at the two largest octaves, per Y:')
for Y,v in sorted(d.items(), key=lambda kv:int(kv[0])):
    big=[r for r in v['rows'] if r['a']>=2048]
    print('   Y=%-13g '%int(Y)+'  '.join('(%d,%d]: rT=%.3f rGb=%.3f'%(r['a'],2*r['a'],r['rT'],r['rGb']) for r in big))
json.dump(dict(n=len(rat),median=float(np.median(rat)),mean=float(rat.mean()),
  se=float(rat.std(ddof=1)/np.sqrt(len(rat))),lo=float(rat.min()),hi=float(rat.max()),
  cross_mean=float(f.mean()),cross_se=float(f.std(ddof=1)/np.sqrt(len(f)))),open('agg.json','w'),indent=1)
