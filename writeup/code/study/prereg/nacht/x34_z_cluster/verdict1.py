import math
from ana34 import rdtr,hl_c,WS
XS=[1250000,1750000,2500000,3500000,5000000,7000000]
out=[]
def P(s):
    print(s);out.append(s)
vals={2:None,6:None,30:None}
rng={2:(0.0105,0.0159),6:(0.0134,0.0202),30:(0.0145,0.0220)}
oka=True
for W in (2,6,30):
    for l in open(f'hl/h_8192_{W}.txt'):
        if l.startswith('cross2_over_W1'):v=float(l.split()[1])
    ok=rng[W][0]<=v<=rng[W][1];oka&=ok
    P(f'P1a W={W}: 2HL[LQ]/W1 at x=8192 = {v:.5f} window {rng[W]} {"in" if ok else "OUT"}')
P('P1a '+('PASS' if oka else 'FAIL'))
okb=True;mx=0;K={W:[] for W in WS}
for x in XS:
    t=rdtr(f'trd/f{x}.txt');w1=sum(t['bin'][i][1] for i in range(32));row=[]
    for W in WS:
        L2=sum(t['l'][W][i][0] for i in range(32));LE=sum(t['l'][W][i][1] for i in range(32))
        c=2*(LE-L2)/w1;row.append(c);mx=max(mx,abs(c));okb&=abs(c)<=0.012
        K[W].append(L2/w1+hl_c(W,0,32))
    P(f'x={x} true 2LQ/W1: '+' '.join('%+.4f'%c for c in row)+' | K_first: '+' '.join('%.3f'%K[W][-1] for W in WS))
P(f'P1b max |2LQ/W1| = {mx:.4f} (limit 0.012) '+('PASS' if okb else 'FAIL'))
m={W:sum(K[W])/len(XS) for W in WS}
P('mean K_first: '+' '.join(f'W={W}: {m[W]:.3f}' for W in WS))
c1=all(3.48<=m[W]<=3.63 for W in (210,2310,30030));d=m[30030]-m[210];c2=-0.05<=d<=0.05;c3=2.87<=m[2]<=2.92
P(f'P1c: three in [3.48,3.63]: {c1}; K(30030)-K(210) = {d:+.3f} in [-0.05,0.05]: {c2}; K(2) in [2.87,2.92]: {c3} -> '+('PASS' if c1 and c2 and c3 else 'FAIL'))
P('OVERALL '+('PASS' if oka and okb and c1 and c2 and c3 else 'FAIL'))
open('verdict_x34_1.txt','w').write('\n'.join(out)+'\n')
