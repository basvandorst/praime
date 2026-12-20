import math,os,sys
from rd36 import rd,tot
HLC=2.844797;C4P_TRUE=0.30749487875889314
r=dict(d4=-4.556293175366e+12,c4p=0.307494877086832,s2w2=1.381294756872e+16);x=262144
def F1(t): return t*math.log(t)-t if t>0 else 0.0
def F3(t):
    if t<=0: return 0.0
    L=math.log(t); return t*(L**3-3*L**2+6*L-6)
def Dth(y):
    s2=F1(y+x)-F1(y);s4=F3(y+x)-F3(y);return (s2*s2-s4)/2
H,W=rd('d2_262144.txt');w0=W[0]
T4=r['d4']+(C4P_TRUE/r['c4p']-1)*(r['d4']+r['s2w2']);W1=2*sum(H['s2w'])
def eps(w):
    y=w['G']['y'];D=tot(w,'D');TH=tot(w,'N3')+T4+HLC*W1-(tot(w,'H')-tot(w0,'H'));Q=tot(w,'Q2')
    return 100*(1+TH/Dth(y)-Q/D),100*(D+TH-Q)/D
def ms(v):
    n=len(v);m=sum(v)/n;sd=math.sqrt(sum((a-m)**2 for a in v)/(n-1));return m,sd/math.sqrt(n),sd,n
far=[eps(W[k]) for k in range(64,129)]
if not os.path.exists('d2c_262144.txt'): print('NOT RUN');sys.exit()
H2,W2=rd('d2c_262144.txt');vf=[eps(W2[k]) for k in sorted(W2)]
for i,nm in ((0,'eps_R'),(1,'eps_A')):
    a=ms([v[i] for v in far]);b=ms([v[i] for v in vf])
    d=b[0]-a[0];sd=math.sqrt(a[1]**2+b[1]**2)
    print('%s: far (k 64..128) %.3f +- %.3f; very far (k 1024..1087, n %d) %.3f +- %.3f (sd %.3f); difference %+.3f +- %.3f (%.1f se)'%(nm,a[0],a[1],b[3],b[0],b[1],b[2],d,sd,d/sd))
    if i==0:
        v='NO DEFICIT, NO DRIFT' if abs(b[0])<=0.35 and abs(d)<=2.58*sd else 'DRIFT or OFFSET'
        print('VERDICT 2c (eps_R): %s'%v)
