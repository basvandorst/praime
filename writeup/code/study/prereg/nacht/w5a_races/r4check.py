import json,sys
from predict import model
from symfind import orbits
ex=json.load(open(sys.argv[1])); n0,n1=int(sys.argv[2]),int(sys.argv[3])
syms=json.load(open('syms_train.json'))
tot=dict(orbit=0,lead=0,accidental=0,leadtie_not_exact=0)
for M in map(int,open('moduli.txt').read().split()):
    G,F,Bk,Bu=model(M,n1)
    E=ex[str(M)]; S=[tuple(x) for x in syms[str(M)]]
    acc=0
    for n in range(n0,n1+1):
        pi=dict(zip(G,E['pi'][str(n)]))
        orb={}
        for o in orbits(M,G,S,n):
            for r in o: orb[r]=o[0]
        f=dict(zip(G,F[n]))
        for i,a in enumerate(G):
            for b in G[i+1:]:
                lt=abs(f[a]-f[b])<1e-9
                if orb[a]==orb[b]: tot['orbit']+=1; continue
                if pi[a]==pi[b]:
                    if lt: tot['lead']+=1
                    else: tot['accidental']+=1; acc+=1
                elif lt: tot['leadtie_not_exact']+=1
    if acc: print(M,'accidental',acc)
print(tot)
