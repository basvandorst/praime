import math
PAREN=[(225,4),(441,5),(1521,8),(4225,9),(8281,10),(13225,14),(43681,15)]
def pq(m):
    p=next(d for d in range(2,m) if m%d==0); return p,m//p
for n,f in PAREN:
    m=math.isqrt(n); p,q=pq(m); b=(q-p)//2
    xy_m=sum(1 for x in range(m) for y in range(m) if (x*x-y*y)%m==0)
    sq_n=len({x*x%n for x in range(n)}) if n<=13225 else None
    xy_n=sum(1 for x in range(n) for y in range(n) if (x*x-y*y)%n==0) if n<=1521 else None
    h=math.sqrt(p*p+q*q); r=(p+q-h)/2; R=h/2
    print(f"n={n:>6}: #x²≡y² mod √n = {xy_m} = 4√n−4f+1 = {4*m-4*f+1} | #kwadraten mod n = {sq_n} vs (n+8f²−2f√n−3√n−4f+4)/4 = {(n+8*f*f-2*f*m-3*m-4*f+4)//4} | #x²≡y² mod n = {xy_n} vs √n(9√n−12f+4) = {m*(9*m-12*f+4)} | r+R = {r+R:.6f} = f | vierkant in hoek = {p*q/(p+q):.4f} = √n/(2f) | tan∠((p,q),diag) = {(q-p)/(q+p):.4f} = b/f = {b/f:.4f}")
