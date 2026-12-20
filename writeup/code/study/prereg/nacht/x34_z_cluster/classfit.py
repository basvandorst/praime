import math,os
from verdict3 import rd
XS=[(40000,'c3'),(56000,'c3'),(80000,'c3'),(112000,'c3'),(160000,'c3'),(224000,'c3'),(320000,'c3'),(448000,'c3'),(600000,'c4'),(850000,'c4')]
P=[]
for x,d in XS:
    if not os.path.exists(f'{d}/hl{x}.txt'):continue
    r,craw,W1,tot,chk=rd(f'{d}/t{x}.txt',f'{d}/hl{x}.txt')
    wa=W1[0]+W1[1];wb=W1[2]+W1[3]
    ra=(r[0]*W1[0]+r[1]*W1[1])/wa;rb=(r[2]*W1[2]+r[3]*W1[3])/wb
    P.append((math.log(x),ra,rb,(ra*wa+rb*wb)/(wa+wb),ra*wa/(wa+wb),rb*wb/(wa+wb)))
def fit(k):
    n=len(P);mx=sum(p[0] for p in P)/n;my=sum(p[k] for p in P)/n;sxx=sum((p[0]-mx)**2 for p in P)
    B=sum((p[0]-mx)*(p[k]-my) for p in P)/sxx;A=my-B*mx
    rms=math.sqrt(sum((p[k]-A-B*p[0])**2 for p in P)/(n-2))
    return my,B,rms/math.sqrt(sxx)
print('post hoc, %d x:'%len(P))
for k,nm in ((1,'r(3 not| h)'),(2,'r(3 | h)'),(3,'r_tot'),(4,'share of r_tot carried by 3 not| h (W1 share 1/3)'),(5,'share carried by 3 | h (W1 share 2/3)')):
    print('  %-52s mean %+.3f slope per ln x %+.3f (se %.3f)'%((nm,)+fit(k)))
