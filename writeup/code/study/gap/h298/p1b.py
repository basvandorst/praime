from mpmath import mp, mpf, sqrt, diff, factorial
mp.dps=40
def f(kk,Y,n,j,m=1): return 2*m*sqrt(Y*(n*kk+j)/kk)
print("%-8s %-6s %-5s %-4s %s"%("Y","K","j","r","f^(r) k^(r+1)/(m j sqrt(Y/n))  / ((-1)^r r!)"))
bad=0; tot=0
for Y in (10**8,10**10,10**12):
    K0=int(1.1447*Y**(1.0/6))
    for n in (1,2,3):
        for jfrac,lab in ((0.9,'j~k'),(0.5,'j~k/2'),(0.05,'j<<k')):
            # dyadic block k in [K, 2K] with 2K <= K0
            K=max(4,K0//2)
            j=max(1,int(jfrac*K))
            ratios=[]
            for kk in (K, int(1.3*K), int(1.7*K), 2*K):
                if kk<=j: continue
                for r in (1,2,3,4):
                    d=diff(lambda t: f(t,mpf(Y),n,j), mpf(kk), r)
                    val=d*mpf(kk)**(r+1)/(mpf(j)*sqrt(mpf(Y)/n))
                    ratios.append((r,float(val/((-1)**r*factorial(r)))))
            for r in (1,2,3,4):
                vs=[v for rr,v in ratios if rr==r]
                tot+=1
                if max(vs)/min(vs)>4 or min(vs)<=0: bad+=1
            if n==1:
                vs1={r:[v for rr,v in ratios if rr==r] for r in (1,2,3,4)}
                print("%-8s %-6d %-5d %-4s %s"%('1e%d'%len(str(Y)[1:]),K,j,lab,
                      ' '.join('r%d:[%.3f,%.3f]'%(r,min(vs1[r]),max(vs1[r])) for r in (1,2,3,4))))
print("\nP1: blocks where any r has spread > 4x or sign change: %d of %d"%(bad,tot))
