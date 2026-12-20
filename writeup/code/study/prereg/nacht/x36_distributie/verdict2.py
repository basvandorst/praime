import math,sys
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
ALL=range(8);C3=(1,3,5,7);N3=(0,2,4,6);BANDS=[(0,1),(2,3),(4,5),(6,7)]
def load(x):
    H,W=rd('d2_%d.txt'%x)
    r=REF[x];T4=r['d4']+(C4P_TRUE/r['c4p']-1)*(r['d4']+r['s2w2']);W1=2*sum(H['s2w'])
    w0=W[0];out={}
    for k in sorted(W):
        w=W[k];y=w['G']['y']
        D=tot(w,'D');TH=tot(w,'N3')+T4+HLC*W1-(tot(w,'H')-tot(w0,'H'));Q=tot(w,'Q2');Dt=Dth(x,y)
        rec=dict(y=y,D=D,Dt=Dt,epsA=100*(D+TH-Q)/D,epsR=100*(1+TH/Dt-Q/D),QD=Q/D,L2D=tot(w,'L2')/D,psi=w['G']['psi'])
        def dl(cells): return 100*((tot(w,'D',cells)-tot(w0,'D',cells))+(tot(w,'N3',cells)-tot(w0,'N3',cells))-(tot(w,'H',cells)-tot(w0,'H',cells))-(tot(w,'Q2',cells)-tot(w0,'Q2',cells)))/tot(w,'D',cells)
        rec['dC3']=dl(C3);rec['dN3']=dl(N3);rec['dB']=[dl(b) for b in BANDS];rec['dTot']=dl(ALL)
        out[k]=rec
    return out
def ms(v):
    n=len(v);m=sum(v)/n
    sd=math.sqrt(sum((a-m)**2 for a in v)/(n-1)) if n>1 else float('nan')
    return m,sd,sd/math.sqrt(n),n
def rule(near,sn,far,sf,lo,hi,top):
    if near<=lo and near+2.58*sn<=top: return 'ORIGIN'
    if near>=hi and far<=near-2.58*math.sqrt(sn*sn+sf*sf): return 'PINNED TOTAL'
    return 'UNDECIDED'
D={}
for x in (262144,131072,65536):
    try: D[x]=load(x)
    except Exception as e: print('x',x,'not available:',e)
if 262144 not in D: print('NOT RUN');sys.exit()
for x in D:
    print('x = %d: origin window (gate side): eps_R %.3f  eps_A %.3f  D/Dt-1 %+.4f percent'%(x,D[x][0]['epsR'],D[x][0]['epsA'],100*(D[x][0]['D']/D[x][0]['Dt']-1)))
    for k in sorted(D[x]):
        if k==0 or (x==262144 and k>15 and k<64): continue
        r=D[x][k]
        print('  k %3d y %9d epsR %+7.3f epsA %+7.3f  D/Dt-1 %+6.3f  Q/D %.4f L2/D %.4f | d(3|h) %+6.2f d(3 not| h) %+6.2f | bands %s'%(k,r['y'],r['epsR'],r['epsA'],100*(r['D']/r['Dt']-1),r['QD'],r['L2D'],r['dC3'],r['dN3'],' '.join('%+6.2f'%v for v in r['dB'])))
G={'near':[(262144,k) for k in (1,2,3)],'middle':[(262144,k) for k in range(4,16)],'far':[(262144,k) for k in range(64,129)]}
if 131072 in D: G['near17']=[(131072,k) for k in (1,2,3)]
if 65536 in D: G['near16']=[(65536,k) for k in (1,2,3)]
S={}
for key in ('epsR','epsA','rho','dC3','dN3','dTot'):
    for g,lst in G.items():
        if key=='rho': v=[D[x][k]['epsA']/D[x][0]['epsA'] for x,k in lst]
        else: v=[D[x][k][key] for x,k in lst]
        S[(key,g)]=ms(v)
    lst=G['near']+G.get('near17',[])
    v=[(D[x][k]['epsA']/D[x][0]['epsA'] if key=='rho' else D[x][k][key]) for x,k in lst]
    m,sd,se,n=ms(v);S[(key,'nearP')]=(m,sd,1.25*se if 'near17' in G else se,n)
    lst=lst+G.get('near16',[])
    v=[(D[x][k]['epsA']/D[x][0]['epsA'] if key=='rho' else D[x][k][key]) for x,k in lst]
    m,sd,se,n=ms(v);S[(key,'nearS')]=(m,sd,1.25*se,n)
print()
for key in ('epsR','epsA','rho','dTot','dN3','dC3'):
    print(key,' '.join('%s %+.3f +- %.3f (sd %.3f, n %d) |'%(g,S[(key,g)][0],S[(key,g)][2],S[(key,g)][1],S[(key,g)][3]) for g in ('near','near17','near16','nearP','nearS','middle','far') if (key,g) in S))
for g in ('far','middle','nearP'):
    print('bands dB (change against the origin window, percent of the band D), group %s:'%g,' '.join('%+.3f +- %.3f'%(ms([D[x][k]['dB'][b] for x,k in (G[g] if g in G else G['near']+G.get('near17',[]))])[0:3:2]) for b in range(4)))
n,sn=S[('epsR','nearP')][0],S[('epsR','nearP')][2];f,sf=S[('epsR','far')][0],S[('epsR','far')][2]
print('\nPRIMARY (X34 convention eps_R, near = k 1..3 at x = 2^18 and 2^17 pooled, se x 1.25): near %.3f +- %.3f, far %.3f +- %.3f -> %s'%(n,sn,f,sf,rule(n,sn,f,sf,0.35,0.9,1.4)))
n,sn=S[('epsR','near')][0],S[('epsR','near')][2]
print('  same rule, near = x = 2^18 only: near %.3f +- %.3f -> %s'%(n,sn,rule(n,sn,f,sf,0.35,0.9,1.4)))
n,sn=S[('rho','nearP')][0],S[('rho','nearP')][2];f,sf=S[('rho','far')][0],S[('rho','far')][2]
print('COMPANION (absolute convention, rho = eps_A / own origin value): near %.3f +- %.3f, far %.3f +- %.3f -> %s'%(n,sn,f,sf,rule(n,sn,f,sf,0.25,0.65,1.0)))
for key in ('epsR','epsA'):
    f,sf=S[(key,'far')][0],S[(key,'far')][2];o=D[262144][0][key]
    print('FAR statement %s: far %.3f +- %.3f; z against 0: %+.1f; z against the origin value %.3f: %+.1f'%(key,f,sf,f/sf,o,(f-o)/sf))
