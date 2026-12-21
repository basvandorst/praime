# Limiting (logarithmic) share of each ordering of the four last-digit classes, with independent random phases for the zeros
import numpy as np, math, itertools, collections, sys, time
Z1=np.load("z5_complex.npy"); Z2=np.load("z5_real.npy")
rng=np.random.default_rng(1247)
NS=int(sys.argv[1]); NZ=float(sys.argv[2])
z1=Z1[np.abs(Z1)<=NZ]; z2=Z2[Z2<=NZ]
a1=1/(0.5+1j*z1); a2=1/(0.5+1j*z2)
# the zeros beyond NZ are replaced by a Gaussian with the right variance
def tail_var(Z,q,T): 
    return float((1/(0.25+Z[np.abs(Z)>T]**2)).sum())+(math.log(q*3000/(2*math.pi))+1)/(2*math.pi*3000)*(2 if Z is Z1 else 1)
v1=tail_var(Z1,5,NZ); v2=tail_var(Z2,5,NZ)
cnt=collections.Counter(); t0=time.time(); done=0
while done<NS:
    n=min(20000,NS-done)
    S1=(np.exp(2j*np.pi*rng.random((n,len(z1))))*a1).sum(axis=1)+(rng.normal(size=n)+1j*rng.normal(size=n))*math.sqrt(v1/2)
    S2=2*np.real((np.exp(2j*np.pi*rng.random((n,len(z2))))*a2).sum(axis=1))+rng.normal(size=n)*math.sqrt(2*v2)
    X=S1.real; Y=S1.imag
    D=np.stack([-X/2-S2/4-0.5, Y/2+S2/4, -Y/2+S2/4, X/2-S2/4-0.5],axis=1)       # digits 1, 3, 7, 9 in units sqrt(x)/ln x
    order=np.argsort(-D,axis=1); code=(np.array([1,3,7,9])[order]*np.array([1000,100,10,1])).sum(axis=1)
    cnt.update(code.tolist()); done+=n
print(f"{NS} samples, zeros to {NZ:.0f} explicit ({len(z1)}+{len(z2)}), {time.time()-t0:.0f}s")
for cd in sorted((int("".join(map(str,q))) for q in itertools.permutations((1,3,7,9))),key=lambda c:-cnt[c]):
    print(cd,f"{cnt[cd]/NS:.2e}",cnt[cd])
