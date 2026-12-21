import math
A={8:14,9:16,10:32,11:56,12:110,13:152,14:284,15:448,16:828,17:1516,18:2680,
19:4912,20:8872,21:15852,22:28724,23:53276,24:96716,25:178096,26:330736,
27:614712,28:1139742,29:2127296}
def mobius(n):
    r=1; d=2; m=n
    while d*d<=m:
        if m%d==0:
            m//=d
            if m%d==0: return 0
            r=-r
        d+=1
    if m>1: r=-r
    return r
def I(n): return sum(mobius(d)*2**(n//d) for d in range(1,n+1) if n%d==0)//n
# singular series for h = t(t+1) over F2, log1p summation
lS=0.0
for d in range(1,61):
    Q=2.0**d
    cnt=I(d)
    if d==1:
        lS+=2*math.log(2.0)                 # P=t and P=t+1 divide h: factor 1/(1-1/2)=2 each
        continue
    lS+=cnt*(math.log1p(-2/Q)-2*math.log1p(-1/Q))
S=math.exp(lS)
print(f"S(h) = {S:.10f}   (4 * tail = {S/4:.10f})")
print(f"{'n':>3} {'A(n)':>10} {'S*2^n/n^2':>14} {'ratio':>8} {'S*I_n^2/2^n':>14} {'ratio2':>9} {'resid2':>11} {'log2|res|':>9}")
for n in sorted(A):
    pred1=S*2**n/n**2
    pred2=S*I(n)**2/2**n
    r1=A[n]/pred1; r2=A[n]/pred2
    res=A[n]-pred2
    print(f"{n:>3} {A[n]:>10} {pred1:>14.1f} {r1:>8.4f} {pred2:>14.1f} {r2:>9.5f} {res:>11.1f} {math.log2(abs(res)):>9.3f}")
