import sys
x=int(sys.argv[1]); C4p=float(sys.argv[2])
def primes(n):
    return [p for p in range(2,n+1) if all(p%q for q in range(2,int(p**.5)+1))]
P=primes(x+5)
def S4(pts):
    s=1.0
    for p in P:
        nu=len(set(t%p for t in pts))
        s*=(1-nu/p)/(1-1/p)**4
    return s
def S4b(pts):
    s=8.0*C4p
    for p in P:
        if p<3: continue
        nu=len(set(t%p for t in pts))
        if p==3: s*=(1-nu/3)/(2/3)**4; continue
        s*=(1-nu/p)/(1-4/p)
    return s
C2=1.32032363169373914785562422002911155686524672056946682
def S(h):
    s=C2
    for p in P:
        if p>2 and h%p==0: s*=(p-1)/(p-2)
    return s
d4=0
for h in range(2,x,2):
    Y=x-h
    t=0
    for d in range(2,Y,2):
        if d==h: continue
        t+=S4b([0,h,d,d+h])*(Y-d)
    d4+=2*t-(S(h)*Y)**2
print("d4",d4)
