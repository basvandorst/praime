import json, math, mpmath, numpy as np
d=json.load(open('/home/bas/praime/writeup/data/study/r63.json'))
L0,L1=10**12,10**12+10**10
lf=[mpmath.log(L0)+(mpmath.log(L1)-mpmath.log(L0))*i/8 for i in range(9)]
norm=d['gaps']/(mpmath.li(L1)-mpmath.li(L0))
print('norm',norm, 'li diff',mpmath.li(L1)-mpmath.li(L0))
def ls(g,t):
    u=mpmath.log(t); o2=d['o2'][str(g)]; o3=d['o3'][str(g)]
    # linear interp in u
    k=min(int((u-lf[0])/(lf[1]-lf[0])),7); w=(u-lf[k])/(lf[1]-lf[0])
    a=o2[k]*(1-w)+o2[k+1]*w
    w3=(u-lf[0])/(lf[8]-lf[0]); b=o3[0]*(1-w3)+o3[1]*w3
    return a+b
law={}
for g in range(276,501,2):
    law[g]=float(mpmath.quad(lambda t: mpmath.exp(ls(g,t))/mpmath.log(t),[L0,L1]))*float(norm)
mx=max(abs(law[g]/d['law_per_gap'][str(g)]-1) for g in law); print('max rel diff per gap',mx)
c={int(k):v for k,v in d['counts'].items()}
for lo,hi in [(276,330),(332,390),(392,500),(276,500)]:
    C=sum(c.get(g,0) for g in law if lo<=g<=hi); L=sum(law[g] for g in law if lo<=g<=hi)
    print(lo,hi,C,round(L,2),round(C/L,4),round((C-L)/L**.5,3),round((C-.84*L)/(.84*L)**.5,2), 'exact poisson two-sided p', )
# sub-range check [1e12,1e12+1e9) law scaling
sub=json.load(open('test.json')) if False else None
# crude sanity: does o2 vary smoothly / small o3
print('o3 range', min(min(v) for v in d['o3'].values()), max(max(v) for v in d['o3'].values()))
# sum of share over g as a rough check: share at g=276 and crude HL
import sympy
