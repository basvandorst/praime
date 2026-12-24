# |G| on the critical line and adjacent-column correlations
import numpy as np, math, mpmath as mp
def G(s):
    s=mp.mpc(s)
    gam=2*(2*mp.pi)**(-s-1)*mp.gamma(s+1)*mp.cos(mp.pi*(s+1)/2)
    two=(1-2**(-2*s-2))*(1-2**s)/((1-2**(2*s))*(1-2**(-s-1)))
    return gam*two*mp.zeta(2*s+2)/mp.zeta(-2*s)
print('|G(-1/2-it)| on the critical line (u = 1/2+it, s = -u):')
for t in [0.3,1,2.5,5,10,20]:
    g=G(-0.5-1j*t); print('  t=%5.1f  |G|=%.12f  arg=%.4f'%(t,abs(g),mp.arg(g)))
print('G(-1/2) (t=0, real):', mp.nstr(G(mp.mpf(-0.5)+1e-12),8))
d=np.load('S8.npz'); S=d['S'].astype(float); P=d['P'].astype(float); xc=float(d['xc']); NMAX=len(S)-1
n=np.arange(NMAX+1); sq=np.ones(NMAX+1,bool); sq[0]=False
for dd in range(2,int(math.isqrt(NMAX))+1): sq[dd*dd::dd*dd]=False
osf=sq&(n%2==1)
print('\ncorrelation of adjacent odd-squarefree columns, r in [0.3,7):')
m=osf&(n>=0.3*xc)&(n<7*xc); idx=n[m]
for lag in [2,4,6,10,30]:
    j=idx+lag; ok=osf[np.minimum(j,NMAX)]&(j<=NMAX); a=S[idx[ok]]/np.sqrt(P[idx[ok]]); b=S[j[ok]]/np.sqrt(P[j[ok]])
    print('  lag %3d: corr=%.4f (n=%d)'%(lag,np.corrcoef(a,b)[0,1],ok.sum()))
print('square relatives: S_{9k}==S_k for all odd sqfree k<=NMAX/9:', bool(np.all(S[idx[idx<=NMAX//9]*9]==S[idx[idx<=NMAX//9]])))
