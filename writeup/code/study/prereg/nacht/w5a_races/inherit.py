import json,sys
from predict import model
from engine import group
ex=json.load(open('exact240_test.json'))
n0,n1=int(sys.argv[1]),int(sys.argv[2])
tot={'even_ok':0,'even_bad':0,'even_Stie':0,'odd':0}
odd=[]
for M in map(int,open('moduli.txt').read().split()):
    G,F,Bk,Bu=model(M,n1); E=ex[str(M)]
    D,GG,ix,mul=group(M); g=len(G)
    sq={}
    for i in range(g): sq.setdefault(mul[i][i],[]).append(i)
    for n in range(n0,n1+1):
        pi=E['pi'][str(n)]
        for i in range(g):
            for j in range(i+1,g):
                if abs(F[n][i]-F[n][j])>=1e-6 or pi[i]==pi[j]: continue
                s=(pi[i]>pi[j])-(pi[i]<pi[j])
                if n%2: tot['odd']+=1; odd.append((M,n,G[i],G[j])); continue
                h=E['pi'][str(n//2)]
                S=lambda a: sum(h[c] for c in sq.get(a,[]))
                d=S(i)-S(j)
                if d==0: tot['even_Stie']+=1; continue
                key=(M,'ok' if (d<0)==(s>0) else 'bad'); tot[key]=tot.get(key,0)+1
                if (d<0)==(s>0): tot['even_ok']+=1
                else: tot['even_bad']+=1
print(tot); print(odd[:20])
