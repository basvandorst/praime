from sympy import factorint, primefactors, totient, divisor_sigma, primerange
n0=6534150553412193640795377701190
S=set(primefactors(n0))
print(sorted(S), S==set(primefactors(int(totient(n0)))), S==set(primefactors(int(divisor_sigma(n0)))))
def smooth(x,S):
    for p in S:
        while x%p==0: x//=p
    return x==1
sols=[]
for r in primerange(2,200000):
    if r in S: continue
    for e in range(2,7):
        sg=(r**(e+1)-1)//(r-1)
        if smooth(sg,S) and not smooth(r-1,S|{r}):
            sols.append((r,e))
print(sols[:10])
if sols:
    r,e=sols[0]; n=n0*r**e
    Pn=set(primefactors(n)); Ps=set(primefactors(int(divisor_sigma(n)))); Pf=set(primefactors(int(totient(n))))
    print("n=",n, "=n0*%d^%d"%(r,e))
    print("P(sigma)",sorted(Ps)); print("P(n)",sorted(Pn)); print("P(phi)",sorted(Pf))
    print(Ps<Pn, Pn<Pf)
