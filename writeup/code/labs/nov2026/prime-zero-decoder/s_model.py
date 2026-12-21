import sys
from s_decode4 import *
Om=0.2*math.pi; w,k,K0=kern(0.0)
M=3_000_000
ms=np.arange(2,M,dtype=np.float64); Lm=np.zeros(len(ms))
pr=PR[PR<M]
for q in pr:
    q=int(q); v=q
    while v<M: Lm[v-2]=math.log(q); v*=q
def Eh(x):
    T=Om*x; g=G[G<=T]
    return (K0/Om)*(1-2*np.cos(g*math.log(x)).sum()/math.sqrt(x)),T,len(g)
rows=[]
for x in np.arange(5000,5040,1.0):
    e,T,n=Eh(float(x)); mod=(Lm*np.sqrt(x/ms)*k(Om*x*np.log(ms/x))).sum()
    L=math.log(x)
    # smooth part of the zero sum: integral of cos(rL) dN(r), N'(r)=ln(r/2pi)/2pi, minus what the discrete sum actually took
    Nsm=T/(2*math.pi)*math.log(T/(2*math.pi*math.e))+7/8
    rows.append((x,e-mod,(n-Nsm),math.sin(T*L),math.cos(T*L)))
R=np.array(rows)
print("residual E - model: mean %.4f  rms %.4f  max %.4f"%(R[:,1].mean(),np.sqrt((R[:,1]**2).mean()),np.abs(R[:,1]).max()))
X=np.column_stack([np.ones(len(R)),R[:,2]*R[:,4],R[:,2]*R[:,3],R[:,3],R[:,4]])
co,res,rk,sv=np.linalg.lstsq(X,R[:,1],rcond=None)
print("fit on [1, S*cos(TL), S*sin(TL), sin(TL), cos(TL)] with S = (zeros counted - smooth count):",np.round(co,4)," rms after fit %.4f"%np.sqrt(((X@co-R[:,1])**2).mean()))
pref=(K0/Om)*2/math.sqrt(5020)
print("predicted coefficient of S*cos(TL): -(pi/Om)*2/sqrt(x) = %.4f"%(-pref))
