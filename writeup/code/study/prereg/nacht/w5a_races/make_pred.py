import json, math, cmath, random
from predict import model
from symfind import orbits
from chars import Lzeros
syms=json.load(open('syms_train.json'))
ex=json.load(open('exact32_pred.json'))
NMAX=120
out={'R1_exact_counts':{},'R2_leaders':{},'R3_orbit_ties':{},'R4_leading_ties':{}}
for M in map(int,open('moduli.txt').read().split()):
    G,F,Bk,Bu=model(M,NMAX)
    S=[tuple(x) for x in syms[str(M)]]
    out['R1_exact_counts'][M]={n:ex[str(M)]['pi'][str(n)] for n in range(25,33)}
    L={};T={};LT={}
    for n in range(25,NMAX+1):
        orb={}
        for o in orbits(M,G,S,n):
            for r in o: orb[r]=o[0]
        lead=[];ties=[];lts=[]
        for i,a in enumerate(G):
            for j in range(i+1,len(G)):
                b=G[j]
                if orb[a]==orb[b]: ties.append((a,b)); continue
                p=F[n][i]-F[n][j]; B=Bk[n][i]+Bk[n][j]+Bu[n]
                if abs(p)<1e-9: lts.append((a,b))
                if abs(p)>B: lead.append((a,b,1 if p>0 else -1))
        L[n]=lead;T[n]=ties;LT[n]=lts
    out['R2_leaders'][M]=L; out['R3_orbit_ties'][M]=T; out['R4_leading_ties'][M]=LT
json.dump(out,open('PRED_1.json','w'))
for M in out['R2_leaders']:
    nl=sum(len(v) for v in out['R2_leaders'][M].values()); nt=sum(len(v) for v in out['R3_orbit_ties'][M].values()); nlt=sum(len(v) for v in out['R4_leading_ties'][M].values())
    print(M,'leader preds',nl,'orbit ties',nt,'leading ties',nlt)
