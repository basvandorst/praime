import sys, math; sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w2a_twinlag/f3')
from model3 import *
mods=load3(['z3_6.txt','z3_7only.txt','z3_8only.txt'])
SS={}
for line in open('f3ssum.txt'):
    L=line.split(); SS[int(L[1])]=(float(L[3]),float(L[5]))
def c(n): return (I3(n)**2/8-I3(n))/SS[n][0]
def M1(a,b): return math.sqrt(c(a)*c(b))*SS[a][1]
V={12:0.21416,13:0.22528,14:0.25202,15:0.25813}
xs=[12,13,14,15]; xb=13.5; yb=sum(V[x] for x in xs)/4; sl=sum((x-xb)*(V[x]-yb) for x in xs)/sum((x-xb)**2 for x in xs)
for n in (16,17): V[n]=yb+sl*(n-xb)
print('V16 %.4f V17 %.4f slope %.4f; check M1(14,15)=%.6e'%(V[16],V[17],sl,M1(14,15)))
SIG={1:0.0078,2:0.0094,3:0.038}
for (a,b) in [(15,16),(16,17),(14,16),(15,17),(14,17)]:
    m=b-a; Va=V[a]; Vb=V[b]
    out=[]
    for name,T in (('(b-1)/2',(b-1)/2),('a/2',a/2)):
        p=pred3(mods,a,b,T,M1(a,b),Va,Vb); out.append((name,T,p))
    ss=1/math.sqrt((3**(a-3)-1)/2); sv=abs(out[0][2])*0.5*math.sqrt((0.01/Va)**2+(0.01/Vb)**2)
    tol=3*math.sqrt(SIG[m]**2+ss**2+sv**2); B=-1.36/(a+0.5) if m==1 else float('nan')
    print('| (%d,%d) | %d | %s | tol %.4f | baseline %.4f |'%(a,b,m,' | '.join('%s T=%.1f: %+.4f'%(n,T,p) for n,T,p in out),tol,B))
