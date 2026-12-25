import numpy as np, json
V=np.load('V_1e9_30000.npy').astype(float); d=V-V.mean(); n=len(d)
F=np.abs(np.fft.rfft(d))**2; freqs=np.fft.rfftfreq(n)
idx=np.argsort(F)[::-1][:12]
tot=F[1:].sum()
print("top periods (period, share of power):")
for i in idx:
    if i==0: continue
    print(round(1/freqs[i],1), round(F[i]/tot,4))
# power in period bands
for lo,hi in [(100,500),(500,1000),(1000,2000),(2000,4000),(4000,10000),(10000,30000)]:
    m=(1/np.maximum(freqs,1e-12)>=lo)&(1/np.maximum(freqs,1e-12)<hi); print(lo,hi,round(F[m].sum()/tot,3))
# expected period of top-of-band directions: sqrt(Y/n) with n=q^2+p'^2 for q~p'~Y^(1/6): n~2Y^(1/3)
Y=1e9; print("sqrt(Y/(2Y^(1/3)))=",np.sqrt(Y/(2*Y**(1/3))), " sqrt(Y/Y^(1/3))=",np.sqrt(Y/Y**(1/3)))
