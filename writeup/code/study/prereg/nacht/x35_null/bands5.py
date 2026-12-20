import math
from verdict2a import load,primes_to
import verdict1 as v
def bandD(x,z0):
    ps=primes_to(z0);w=2.0
    for l in ps:w*=l/(l-1)
    N=x//2;S=[2.0]*N
    for l in ps:
        a=l/(l-1);b=l*(l-2)/((l-1)**2)
        for j in range(N):
            S[j]*=a if j%l==0 else b
    D=[0.0]*4
    for j in range(1,N):
        b=32*j//N
        for g,(lo,hi) in enumerate(v.BANDS[:4]):
            if lo<=b<hi:D[g]+=2*w*w*S[j]*(N-j)
    return D
out=open('bands_x35_5.txt','w')
for x,z0 in ((262144,19),(262144,31),(1048576,31),(1048576,47)):
    T=load(f'c2/btr_{x}_{z0}.txt');P=load(f'c2/bpin_{x}_{z0}.txt')[0];n=len(T);D=bandD(x,z0)
    q=lambda t,g:t['E2'][g]-2*t['LE'][g]+t['L2'][g]
    s='x=2^%d z0=%d  origin deficit of sum (E - L_2)^2 by band, percent of the band D (translate sd): '%(round(math.log2(x)),z0)
    e=[]
    for g in range(4):
        vv=[q(t,g) for t in T];m=sum(vv)/n;sd=math.sqrt(sum((a-m)**2 for a in vv)/(n-1))
        e.append(-100*(q(P,g)-m)/D[g]);s+=' B%d %+.3f (%.3f) ratio %.3f;'%(g+1,e[-1],100*sd/D[g],q(P,g)/m)
    s+='  | B1:B2:B3:B4 relative to B1 = 1 : %.2f : %.2f : %.2f'%(e[1]/e[0],e[2]/e[0],e[3]/e[0])
    print(s);out.write(s+'\n')
s='primes (X34, 2^20 .. 2^24): eps by band 2.00, 1.79, 1.22, 0.60 percent of the band D = 1 : 0.90 : 0.61 : 0.30'
print(s);out.write(s+'\n')
