# Hoeveel informatie over f zit er in n mod l^(j+1)? Gemiddeld aantal mogelijkheden voor f mod l^j, over alle oneven semipriemen p<q, n <= 600000.
import math
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
LIM=600000; P=primes(LIM//3+1); S=[]
for i,p in enumerate(P):
    if p==2: continue
    for q in P[i+1:]:
        if p*q>LIM: break
        S.append((p*q,(p+q)//2))
print(len(S),"semipriemen")
for l in (2,3,5,7):
    for j in range(1,7):
        if l**(j+1)>100000: break
        for extra in (0,1):   # n mod l^(j+extra)
            M=l**(j+extra); L=l**j
            T={}
            for n,f in S: T.setdefault(n%M,set()).add(f%L)
            avg=sum(len(T[n%M]) for n,f in S)/len(S)
            print(f"  f mod {l}^{j}={L:>6} uit n mod {l}^{j+extra}={M:>7}: gem. {avg:7.2f} opties van {L:>6}  -> ontbrekende bits {math.log2(avg):5.2f}, bekende bits {math.log2(L)-math.log2(avg):5.2f}")
