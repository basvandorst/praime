import numpy as np, math
L=10**8
s=np.ones(L+1,dtype=bool); s[:2]=False
for i in range(2,int(L**0.5)+1):
    if s[i]: s[i*i::i]=False
p=np.nonzero(s)[0]
tw=p[:-1][p[1:]-p[:-1]==2].astype(np.float64)
Dsum=float(np.sum(2.0/(tw*(tw+2))))
E=float(np.sum(-np.log1p(-1.0/tw)-1.0/tw))
B2=1.902160583104   # Nicely's extrapolated Brun constant (HL-based)
SL=(B2+Dsum)/2
Pinf=math.exp(SL+E)
Px=float(np.prod(1.0/(1.0-1.0/tw)))
print("twin pairs <=1e8:",len(tw),"partial product P(1e8)=",Px)
print("D=sum 2/(t(t+2))=",Dsum," E=",E," S_L=",SL)
print("P(inf) from Brun constant:",Pinf," pi=",math.pi," ratio",Pinf/math.pi)
# consistency with page: P(23887065569)=3.024374573 -> implied tail
x=23887065569.0; C2=0.6601618158
print("HL tail estimate 2*C2/ln(x) at page bound:",2*C2/math.log(x),"-> P(inf)~",3.024374573*math.exp(2*C2/math.log(x)))
for B in (1.90216,1.9021605831,1.95,2.0):
    print("if B2=",B,"then P(inf)=",math.exp((B+Dsum)/2+E))
