import sys, math; sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w2a_twinlag')
from model import load, I, mob
NM=24
base='/home/bas/tien-experimenten/nacht/w2a_twinlag/'
mods=load(base+'n28/z12_28.txt')+load(base+'n28/z13_28.txt')
def perdeg(a,b):
    out={}
    for m in mods: out[m['D']]=out.get(m['D'],0)+m['w']/m['Phi']*m['C'][(a-NM)*4+(b-a)]
    return out
SS={}
for fn in (base+'ssum.txt',base+'n28/ssum28.txt'):
    for line in open(fn):
        L=line.split(); SS[int(L[1])]=(float(L[3]),float(L[5]))
def c(n): return I(n)*(I(n)-1)/SS[n][0]
def M1(a,b): return math.sqrt(c(a)*c(b))*SS[a][1]
VM={20:0.57497,21:0.59957,22:0.60572,23:0.61539,24:0.62829,25:0.64604,26:0.6641,27:0.6636}
xs=sorted(VM); xb=sum(xs)/len(xs); yb=sum(VM.values())/len(xs)
sl=sum((x-xb)*(VM[x]-yb) for x in xs)/sum((x-xb)**2 for x in xs)
def V(n): return VM[n] if n in VM else yb+sl*(n-xb)
def cut(pd,T):
    fl=math.floor(T); s=sum(v for D,v in pd.items() if D<=fl)
    frac=T-fl
    if frac>0: s+=frac*pd.get(fl+1,pd[13])
    return s
SIG={1:0.0059,2:0.0030,3:0.0031}
B2PAIRS={1:[-1.55,-2.08,-1.64,-1.78,-1.56,-1.76,-1.71,-0.05928*26.5],2:[-1.17,-1.18,-1.16,-1.13,-1.28,-1.02,-0.04395*25.5],3:[-0.88,-0.70,-0.73,-0.79,-0.87,-0.02430*24.5]}
B2={m:sum(v)/len(v) for m,v in B2PAIRS.items()}
print('V28 %.4f (slope %.5f over n=20..27); c28 %.6e; I28 %d; B2 %s'%(V(28),sl,c(28),I(28),' '.join('%d:%.3f'%(m,B2[m]) for m in B2)))
print('| pair | lag | pred T=(b-1)/2 | tol | window | rule a/2 (no verdict) | B1 | B2 |')
print('|---|---|---|---|---|---|---|---|')
for a in (27,26,25):
    b=28; m=b-a; pd=perdeg(a,b); pre=4*M1(a,b)/(I(a)*I(b))/math.sqrt(V(a)*V(b))
    p=pre*cut(pd,(b-1)/2); pa=pre*cut(pd,a/2)
    ss=(1-p*p)/math.sqrt(2**(a-2)-1); sv=abs(p)*0.5*(0.007/V(28)); tol=3*math.sqrt(SIG[m]**2+ss**2+sv**2)
    b1=-2**(-m/2)/(a/2-2); b2=B2[m]/(a+0.5)
    print('| (%d,%d) | %d | %+.4f | %.4f | [%+.4f, %+.4f] | %+.4f (T=%.1f) | %+.4f | %+.4f |'%(a,b,m,p,tol,p-tol,p+tol,pa,a/2,b1,b2))
    print('   per-degree:',' '.join('%d:%+.4f'%(D,pre*pd[D]) for D in sorted(pd)))
