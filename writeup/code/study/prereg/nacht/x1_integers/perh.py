import math
x=65536
C3p=0.635166354300828
diag={};E={};S={};D4={};W1={}
for l in open('d16'):
    j,v=l.split(); diag[int(j)]=float(v)
for l in open('d16.E'):
    j,e,s=l.split(); E[int(j)]=float(e); S[int(j)]=float(s)
for l in open('d16.hl'):
    j,r,w=l.split(); D4[int(j)]=float(r); W1[int(j)]=float(w)
def s3(h):
    if h%3: return 0
    s=9*C3p; m=h//2
    while m%3==0: m//=3
    p=5
    while p*p<=m:
        if m%p==0:
            s*=(p-1)/(p-3)
            while m%p==0: m//=p
        p+=2
    if m>1 and m!=3: s*=(m-1)/(m-3)
    return s
res={}
for j in E:
    h=2*j
    n3=0
    if h%3==0 and x-2*h>=1:
        n3=2*s3(h)*(math.lgamma(x-h+1)-math.lgamma(h+1))
    res[j]=E[j]**2-diag[j]-n3-D4[j]
import collections
grp=collections.defaultdict(lambda:[0,0,0,0,0])
for j in res:
    h=2*j
    if h>x*0.8: continue
    key=(h%3==0, round(S[j],1) if S[j]<3 else 'big')
    key=(h%3==0, h%5==0)
    g=grp[key]
    g[0]+=res[j]; g[1]+=diag[j]; g[2]+=W1[j]; g[3]+=S[j]*(x-h); g[4]+=1
for k,g in sorted(grp.items()):
    print(k, f"n={g[4]} res/diag={g[0]/g[1]:.4f} res/W1={g[0]/g[2]:.3f} res/(S w)={g[0]/g[3]:.3f} W1/(Sw)={g[2]/g[3]:.3f}")
