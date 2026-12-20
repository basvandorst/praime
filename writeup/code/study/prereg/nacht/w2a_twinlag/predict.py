import sys, math; sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w2a_twinlag')
from model import *
SS={}
for line in open('/home/bas/tien-experimenten/nacht/w2a_twinlag/ssum.txt'):
    L=line.split(); SS[int(L[1])]=(float(L[3]),float(L[5]))
def c(n): return I(n)*(I(n)-1)/SS[n][0]
def M1(a,b): return math.sqrt(c(a)*c(b))*SS[a][1]
VTRAIN={20:0.57497,21:0.59957,22:0.60572,23:0.61539,24:0.62829,25:0.64604}
xs=sorted(VTRAIN); xb=sum(xs)/len(xs); yb=sum(VTRAIN.values())/len(xs)
slope=sum((x-xb)*(VTRAIN[x]-yb) for x in xs)/sum((x-xb)**2 for x in xs)
def V(n): return VTRAIN[n] if n in VTRAIN else yb+slope*(n-xb)
def cut(pd,T):
    s=0
    for D,v in pd.items():
        if D<=math.floor(T): s+=v
        elif D==math.floor(T)+1: s+=(T-math.floor(T))*v
    return s
def pred(mods,a,b,rule='(b-1)/2'):
    T={'(b-1)/2':(b-1)/2,'a/2':a/2}[rule]
    return 4*M1(a,b)/(I(a)*I(b))*cut(perdeg(mods,a,b),T)/math.sqrt(V(a)*V(b)), T
if __name__=='__main__':
    mods=load('z12.txt')+load('z13.txt')
    print('V slope %.5f V26 %.4f V27 %.4f'%(slope,V(26),V(27)))
    print('check c(25)=%.6e M1(24,25)=%.8e'%(c(25),M1(24,25)))
    for (a,b) in [(26,27),(25,27),(24,27),(25,26),(24,26),(23,26),(24,25),(23,25),(22,25)]:
        p1,T1=pred(mods,a,b); p2,T2=pred(mods,a,b,'a/2')
        print('(%d,%d) pred[(b-1)/2,T=%.1f] %.4f  pred[a/2,T=%.1f] %.4f'%(a,b,T1,p1,T2,p2))
