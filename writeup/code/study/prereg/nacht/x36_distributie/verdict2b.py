import math,os
from rd36 import rd,tot
HLC=2.844797
C4P_TRUE=0.30749487875889314
REF={262144:dict(d4=-4.556293175366e+12,c4p=0.307494877086832,s2w2=1.381294756872e+16),
     131072:dict(d4=-1.042632448445e+12,c4p=0.307494875846032,s2w2=1.726223729980e+15),
     65536:dict(d4=-2.375550678935e+11,c4p=0.307494871963090,s2w2=2.156893092961e+14)}
def F1(t): return t*math.log(t)-t if t>0 else 0.0
def F3(t):
    if t<=0: return 0.0
    L=math.log(t); return t*(L**3-3*L**2+6*L-6)
def Dth(x,y):
    s2=F1(y+x)-F1(y)-(math.log(2)**2*math.floor(math.log2(x)) if y==0 else 0.0)
    s4=F3(y+x)-F3(y)
    return (s2*s2-s4)/2
def eps(x,w,w0,H):
    r=REF[x];T4=r['d4']+(C4P_TRUE/r['c4p']-1)*(r['d4']+r['s2w2']);W1=2*sum(H['s2w'])
    y=w['G']['y'];D=tot(w,'D');TH=tot(w,'N3')+T4+HLC*W1-(tot(w,'H')-tot(w0,'H'));Q=tot(w,'Q2');Dt=Dth(x,y)
    return 100*(1+TH/Dt-Q/D),100*(D+TH-Q)/D,y
FR=('8','4','2')
out={}
for x in (262144,131072,65536):
    H,W=rd('d2_%d.txt'%x);w0=W[0];e0=eps(x,w0,w0,H)
    line='x %d origin eps_R %.3f eps_A %.3f |'%(x,e0[0],e0[1])
    for fr in FR:
        fn='d2b_%d_%s.txt'%(x,fr)
        if not os.path.exists(fn): line+=' y=x/%s not run |'%fr;continue
        H2,W2=rd(fn);e=eps(x,W2[0],w0,H)
        out.setdefault(fr,[]).append((e[0]/e0[0],e[1]/e0[1],e[0],e[1]))
        line+=' y=x/%s (y %d): eps_R %.3f eps_A %.3f rho_R %.3f rho_A %.3f |'%(fr,e[2],e[0],e[1],e[0]/e0[0],e[1]/e0[1])
    for k in (1,2,3):
        e=eps(x,W[k],w0,H);out.setdefault('k%d'%k,[]).append((e[0]/e0[0],e[1]/e0[1],e[0],e[1]))
    print(line)
def ms(v):
    n=len(v);m=sum(v)/n;sd=math.sqrt(sum((a-m)**2 for a in v)/(n-1)) if n>1 else float('nan')
    return m,sd/math.sqrt(n),n
S={}
for key in FR+('k1','k2','k3'):
    if key not in out: continue
    S[key]=(ms([v[0] for v in out[key]]),ms([v[1] for v in out[key]]))
    print('%-3s rho_R %.3f +- %.3f   rho_A %.3f +- %.3f  (n %d; k1..k3 are the cycle 2 windows, shown for the curve)'%(('x/'+key) if key in FR else key,S[key][0][0],S[key][0][1],S[key][1][0],S[key][1][1],S[key][0][2]))
if '8' in S and S['8'][0][2]==3:
    r,se=S['8'][0][0],S['8'][0][1]
    v='LEFT END (gone as soon as the left end leaves 0)' if r<=0.25 else 'CONTINUOUS in y/x' if r>=0.65 else 'IN BETWEEN'
    print('VERDICT 2b (rho_R at y = x/8, three x): %.3f +- %.3f -> %s'%(r,se,v))
else: print('VERDICT 2b: NOT RUN / INCOMPLETE')
