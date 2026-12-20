import collections
rows=[l.split() for l in open('test2/R5.txt') if not l.startswith('DONE')]
d=[dict(kv.split('=') for kv in r[1:]) | {'c':r[0]} for r in rows]
print('R5 c tested',len(d))
inc=sum(1 for x in d if int(x['incons'])>0 or x['same']=='0'); print('R5a inconsistent c:',inc)
print('R5b squarefree exceptions:',sum(int(x['sqexc']) for x in d))
irr=[x for x in d if x['kind']=='irr']; print('R5c irreducible-b c:',len(irr),'fit:',sum(1 for x in irr if int(x['nfits'])>0),'unique:',sum(1 for x in irr if int(x['nfits'])==1))
sq=[x for x in d if x['kind']=='sqf']; print('R5d squarefree reducible-b c:',len(sq),'fit:',sum(1 for x in sq if int(x['nfits'])>0))
print('kinds',collections.Counter(x['kind'] for x in d))
print('adm/sum profile',collections.Counter((x['kind'],x['adm'],x['sum']) for x in d).most_common(12))
