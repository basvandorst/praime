import sys, math
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w4a_zerostats')
from ana import *
import hl
fn=sys.argv[1]; D=int(sys.argv[2])
a=load(fn); N=D-2; Phi=2**D-1
dd={}
for c in (0,1):
    for k,v in a.items():
        if len(k)==3 and k[1]==N and k[2]==c: dd[k[0]]=[p+q for p,q in zip(dd[k[0]],v)] if k[0] in dd else list(v)
w=dd['G'][0]; t3=dd['T3']
pairs=[(x,y) for x in range(1,13) for y in range(x,13) if x+y<26]
mx=0; mi=0; n=0; out=[]
for i,(x,y) in enumerate(pairs):
    if x+y>=D: continue
    T=sum(hl.npi(e)*e**3 for e in range(1,min(x,y)+1) if x%e==0 and y%e==0)
    pred=-(Phi*(1+T)-(2**x+1)*(2**y+1)*(2**(x+y)+1))/((Phi-1)*2**(x+y))
    re=t3[2*i]/w; im=t3[2*i+1]/w
    mx=max(mx,abs(re-pred)); mi=max(mi,abs(im)); n+=1
    out.append('%d,%d:%.6f/%.6f'%(x,y,re,pred))
print(('PASS' if mx<=1e-6 and mi<=1e-6 else 'FAIL')+' L9 D=%d cells %d max|re err| %.2e max|im| %.2e chars %d'%(D,n,mx,mi,w))
print('   '+' '.join(out))
