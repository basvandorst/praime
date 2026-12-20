import json,sys
from sym import orbits, stabilizer
ex=json.load(open(sys.argv[1])); n0,n1=int(sys.argv[2]),int(sys.argv[3])
tot_pred=tot_obs=extra=missing=0
for M,E in ex.items():
    m=int(M); G=E['G']
    for n in range(n0,n1+1):
        pi=dict(zip(G,E['pi'][str(n)]))
        orb=orbits(m,n)
        pred=set()
        for o in orb:
            for i in range(len(o)):
                for j in range(i+1,len(o)): pred.add((o[i],o[j]))
        obs=set((a,b) for i,a in enumerate(G) for b in G[i+1:] if pi[a]==pi[b])
        tot_pred+=len(pred); tot_obs+=len(obs)
        if pred-obs: missing+=len(pred-obs); print('PRED NOT TIED',M,n,sorted(pred-obs)[:5])
        if obs-pred: extra+=len(obs-pred); print('EXTRA TIE',M,n,sorted(obs-pred)[:6])
print('pred',tot_pred,'obs',tot_obs,'missing',missing,'extra',extra)
