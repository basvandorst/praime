from math import isqrt
sols=[]
for c in range(1,3*10**6):
    if c%10==0: continue
    s=str(c*c); L=int(s[::-1])
    D=4*L-3; r=isqrt(D)
    if r*r!=D or (r-1)%2: continue
    a=(r-1)//2
    M=str(c*(2*a+1))
    print(c,a,s,L,M, M==M[::-1], len(M)==len(str(L)))
