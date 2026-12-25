# gapH127 post-hoc (exploratory, NOT registered): is V - mean in quadrature with P at the depth lines?
import json, glob, numpy as np, math
chunks = sorted(glob.glob('hb_*_512.json'), key=lambda f: int(f.split('_')[1]))
Y=[];V=[];B=[];P=[];M=[]
for f in chunks:
    d=json.load(open(f)); Y+=d['Y'];V+=d['V'];B+=d['B'];P+=d['P'];M+=d['M']
V=np.array(V,float);B=np.array(B,float);P=np.array(P);M=np.array(M);n=len(V)
dV=V-V.mean();dP=P-P.mean();dM=M-M.mean();dB=B-B.mean()
def hilbert(a):
    F=np.fft.fft(a); h=np.zeros(n); h[1:n//2]=2; h[0]=1; h[n//2]=1 if n%2==0 else 0
    return np.imag(np.fft.ifft(F*h))   # quadrature component
HP=hilbert(dP)
def corr(a,b): return float(np.corrcoef(a,b)[0,1])
print(f"corr(V,P)={corr(dV,dP):.3f}  corr(V,H[P])={corr(dV,HP):.3f}  corr(M,H[P])={corr(dM,HP):.3f}  corr(B,P)={corr(dB,dP):.3f} corr(B,H[P])={corr(dB,HP):.3f}")
# derivative test: smoothed finite difference of P
dPd=np.gradient(dP); print(f"corr(V, dP/dY)={corr(dV,dPd):.3f}")
# cross-correlation V vs P by lag
lags=list(range(-600,601,25)); cc=[]
for L in lags:
    if L>=0: cc.append(corr(dV[L:],dP[:n-L]))
    else: cc.append(corr(dV[:n+L],dP[-L:]))
print("lag:  "+" ".join(f"{L:5d}" for L in lags)); print("ccVP: "+" ".join(f"{c:5.2f}" for c in cc))
# per-line phase of V relative to P (Hann window) at P's top 8 lines, and per-line |V|/|P|
w=np.hanning(n); FV=np.fft.rfft(dV*w); FP=np.fft.rfft(dP*w); FM=np.fft.rfft(dM*w); SP=np.abs(FP)**2
freqs=np.fft.rfftfreq(n); per=1/np.maximum(freqs,1e-12)
top=[i for i in np.argsort(SP)[::-1] if i>=3][:8]
print("line period | V/P amp, phase/pi | M/P amp, phase/pi")
for i in top:
    r=FV[i]/FP[i]; m=FM[i]/FP[i]
    print(f"{per[i]:8.1f} | {abs(r):5.2f} {np.angle(r)/math.pi:6.2f} | {abs(m):5.2f} {np.angle(m)/math.pi:6.2f}")
# fraction of V's variance explained by (P, H[P]) jointly
X=np.stack([dP,HP],1); beta=np.linalg.lstsq(X,dV,rcond=None)[0]; R=dV-X@beta
print(f"regression V ~ a P + b H[P]: a={beta[0]:.3f} b={beta[1]:.3f} R^2={1-R.var()/dV.var():.3f}")
X=np.stack([dP,HP],1); beta=np.linalg.lstsq(X,dB,rcond=None)[0]; R=dB-X@beta
print(f"regression B ~ a P + b H[P]: a={beta[0]:.3f} b={beta[1]:.3f} R^2={1-R.var()/dB.var():.3f}")
json.dump(dict(corrVP=corr(dV,dP),corrVHP=corr(dV,HP),corrMHP=corr(dM,HP),corrBP=corr(dB,dP),corrBHP=corr(dB,HP),lags=lags,ccVP=cc,
    lines=[dict(period=float(per[i]),VP_amp=float(abs(FV[i]/FP[i])),VP_phase=float(np.angle(FV[i]/FP[i])/math.pi),MP_amp=float(abs(FM[i]/FP[i])),MP_phase=float(np.angle(FM[i]/FP[i])/math.pi)) for i in top]),open('quad.json','w'),indent=1)
