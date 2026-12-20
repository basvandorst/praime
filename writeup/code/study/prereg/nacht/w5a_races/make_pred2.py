import json
from predict import model
ex=json.load(open('exact120_test.json'))
PER={7:3,11:7,13:7,19:60,25:60,31:60,73:9,91:9,109:1,49:21,35:21,4:2,8:8,16:24,32:24,5:2,15:8,17:24,21:12,28:6,69:14,12:2}
def part(E,n):
    d={}
    for r,v in zip(E['G'],E['pi'][str(n)]): d.setdefault(v,[]).append(r)
    return sorted(sorted(p) for p in d.values() if len(p)>1)
out={'ties':{},'leaders':{}}
for M in map(int,open('moduli.txt').read().split()):
    G,F,Bk,Bu=model(M,240)
    if M!=64:
        p=PER.get(M,1); T={}
        for n in range(121,241):
            m=n
            while m>120: m-=p
            T[n]=part(ex[str(M)],m) if m>=61 else None
            assert m>=61
        out['ties'][M]=T
    L={}
    for n in range(121,241):
        L[n]=[(G[i],G[j],1 if F[n][i]>F[n][j] else -1) for i in range(len(G)) for j in range(i+1,len(G)) if abs(F[n][i]-F[n][j])>1e-6]
    out['leaders'][M]=L
json.dump(out,open('PRED_2.json','w'))
print('tie pairs predicted',sum(sum(len(s)*(len(s)-1)//2 for s in v) for T in out['ties'].values() for v in T.values()))
print('leader predictions',sum(len(v) for L in out['leaders'].values() for v in L.values()))
