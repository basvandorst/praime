import math
from rd36 import rd,tot
H,W=rd('d2_262144.txt');H2,W2=rd('d2c_262144.txt');w0=W[0]
ALL=range(8);C3=(1,3,5,7);N3=(0,2,4,6);B=[(0,1),(2,3),(4,5),(6,7)]
def dl(w,cells): return 100*((tot(w,'D',cells)-tot(w0,'D',cells))+(tot(w,'N3',cells)-tot(w0,'N3',cells))-(tot(w,'H',cells)-tot(w0,'H',cells))-(tot(w,'Q2',cells)-tot(w0,'Q2',cells)))/tot(w0,'D',cells)
def ms(v):
    n=len(v);m=sum(v)/n;sd=math.sqrt(sum((a-m)**2 for a in v)/(n-1));return m,sd/math.sqrt(n)
grp={'far (k 64..128)':[W[k] for k in range(64,129)],'very far (k 1024..1087)':[W2[k] for k in sorted(W2)],'middle (k 4..15)':[W[k] for k in range(4,16)]}
grp['far + very far']=grp['far (k 64..128)']+grp['very far (k 1024..1087)']
print('origin minus shifted window, in percent of the ORIGIN diagonal of the cell: -(dD + dT3 - dHd - dQ2)/D_0 = eps_cell(0) - eps_cell(k) D_k/D_0')
for g,ws in grp.items():
    t=ms([-dl(w,ALL) for w in ws]);a=ms([-dl(w,N3) for w in ws]);b=ms([-dl(w,C3) for w in ws])
    bands=[ms([-dl(w,c) for w in ws]) for c in B]
    rat=[(-dl(w,N3))-(-dl(w,C3)) for w in ws];d=ms(rat)
    print('%-26s total %.3f +- %.3f | 3 not| h %.3f +- %.3f | 3 | h %.3f +- %.3f | difference %.3f +- %.3f, ratio %.2f | bands %s | D_k/D_0 %.2f'%(g,t[0],t[1],a[0],a[1],b[0],b[1],d[0],d[1],a[0]/b[0],' '.join('%.2f+-%.2f'%x for x in bands),sum(tot(w,'D') for w in ws)/len(ws)/tot(w0,'D')))
print('class shares of D_0: 3 not| h %.3f, 3 | h %.3f'%(tot(w0,'D',N3)/tot(w0,'D'),tot(w0,'D',C3)/tot(w0,'D')))
