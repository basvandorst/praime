import json
from feat import split,deg,pmod
from lib import pi2
from runcell import locC_co
def mulmod(a,b,m):
    r=0
    while b:
        if b&1: r^=a
        b>>=1;a<<=1
    return pmod(r,m) if deg(m)>0 else 0
T=json.load(open('x4_tables.json'))
P={'R':{},'B8':{},'B12':{},'B16':{},'E':{},'D':{},'C':{}}
def resid(b):
    return range(1<<deg(b)) if deg(b)>0 else [0]
for cs,v in T.items():
    b=v['b'];tab={int(r):s for r,s in v['table'].items()}
    db=max(deg(b),0)
    for m in range(8,16):
        S=len(tab)*2**(m-db); E=(-1)**m*2**(m-db)*sum(tab.values())
        N=4*m; nv=2**m*pi2(N)/2**N
        kap=1-(-1)**m*sum(tab.values())/len(tab)
        P['R']['%s_%d'%(cs,m)]={'S':S,'sum_mu':E,'naive':nv,'kappa':kap,'pred_I':nv*kap}
    for j,key,ms in ((2,'B8',range(4,8)),(3,'B12',range(3,6)),(4,'B16',range(2,4))):
        for m in ms:
            S=0;E=0
            for r in resid(b):
                x=r
                for _ in range(j-1): x=mulmod(x,r,b)
                x=pmod(x,b) if deg(b)>0 else 0
                if x in tab:
                    S+=1;E+=tab[x]
            hdeg=j*m
            E=E*(-1)**hdeg*2**(m-db);S=S*2**(m-db)
            ent={'S':S,'sum_mu':E}
            if key=='B8':
                N=8*m; nv=2**m*pi2(N)/2**N
                ent['naive']=nv; ent['pred_I']=nv*(1-E/S) if S else 0
            P[key]['%s_%d'%(cs,m)]=ent
Efam={'F01':['2','0','1'],'F03':['8','0','1'],'F06':['d','1','1'],'F07':['1','2','1'],'F09':['b','2','1'],'F25':['1','6','1'],
      'F10':['2','0','0','1'],'F12':['7','1','0','1'],'F13':['1','2','0','1'],'F15':['4','0','0','1'],'F22':['7','0','2','1'],'F23':['b','0','0','1']}
for i,co in Efam.items():
    k=len(co)-1; C=locC_co(co)
    ms=range(16,23) if k==2 else range(11,21)
    for m in ms:
        degs=[(int(x,16).bit_length()-1) if int(x,16) else None for x in co]
        N=max(degs[t]+t*m for t in range(k+1) if degs[t] is not None)
        nv=C*2**m*pi2(N)/2**N
        P['E']['%s_%d'%(i,m)]={'co':co,'C':C,'N':N,'naive':nv,'pred_I':nv}
for c in ('8','a'):
    for m in range(16,25):
        P['D']['%s_%d'%(c,m)]={'sum_mu':(-2**(m//3) if m%3==0 else 0)}
for m in (17,20,23): P['D']['2_%d'%m]={'sum_mu':0}
for m in (16,19,22): P['D']['20_%d'%m]={'sum_mu':0}
for c in ('2','3','6','7','9','a','b','c','d','e'):
    for m in range(6,11):
        if c in ('2','3'): e=(-1)**(m*(m+1)//2)
        elif c=='6': e=0 if m%2==0 else (-1)**(m*(m+1)//2)
        elif c=='7': e=0 if m%2==0 else (-1)**(m*(m-1)//2)
        else: e=0
        P['C']['%s_%d'%(c,m)]={'eps_forced':e}
json.dump(P,open('predictions_1.json','w'),indent=0,sort_keys=True)
for k,v in P.items(): print(k,len(v))
