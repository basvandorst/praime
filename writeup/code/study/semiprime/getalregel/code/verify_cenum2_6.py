# Verify the smallest "hold 0/10" hits from results/cenum2_6.txt on ALL odd semiprimes p<q with n<=3000.
# Run: python3 -I code/verify_cenum2_6.py > results/verify_cenum2_6.txt
import math
def isqrt(x): return math.isqrt(x) if x>=0 else None
def csqrt(x):
    if x<0: return None
    r=math.isqrt(x); return r if r*r==x else r+1
def popc(x): return bin(abs(x)).count('1')
def tri(x): return x*(x+1)//2
def dsum(x): return sum(map(int,str(abs(x))))
def dprod(x):
    r=1
    for c in str(abs(x)): r*=int(c)
    return r
def rev(x): return int(str(abs(x))[::-1])*(1 if x>=0 else -1)
def fdiv(a,b): return None if b==0 else a//b
def fmod(a,b): return None if b==0 else a%b
def ceilsqrt(n): return csqrt(n)

def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
P=primes(3000)
semis=[]
for i,p in enumerate(P):
    if p==2: continue
    for q in P[i+1:]:
        if p*q>3000: break
        semis.append((p*q,p,q))
semis.sort()
given={15,21,39,55,57}; hold={33,35,51,65,77,85,91,95,115,119}

F={
 'f: popc(n^3-171)': ('f', lambda n: popc(n**3-171)),
 'f: csqrt(60*(n%16)) % 13': ('f', lambda n: fmod(csqrt(60*(n%16)),13)),
 'f: dsum(csqrt(64*tri(n))) % 12': ('f', lambda n: fmod(dsum(csqrt(64*tri(n))),12)),
 'f: (tri(n)^2 % 1830) % 13': ('f', lambda n: (tri(n)**2%1830)%13),
 'f: n//18 + popc(tri(n+24))': ('f', lambda n: n//18+popc(tri(n+24))),
 'b: 25 // (dprod(n+12) % 17)': ('b', lambda n: fdiv(25, dprod(n+12)%17)),
 'b: (48^3 % (n+4)) // 7': ('b', lambda n: (48**3%(n+4))//7),
 'b: dsum(tri(tri(n-19))) // 3': ('b', lambda n: dsum(tri(tri(n-19)))//3),
 'b: (n - dprod(n-6)) // 6': ('b', lambda n: (n-dprod(n-6))//6),
 'b: (rev(24n) % n) // 3': ('b', lambda n: (rev(24*n)%n)//3),
 'f-csqrt: csqrt((169 % n)//11)': ('d', lambda n: csqrt((169%n)//11)),
 'f-csqrt: tri((1000 % n)//14)': ('d', lambda n: tri((1000%n)//14)),
 'f-csqrt: tri(isqrt(tri(n^2)) % 3)': ('d', lambda n: tri(isqrt(tri(n*n))%3)),
}
print(f"{len(semis)} odd semiprimes p<q with n<=3000\n")
for name,(t,fn) in F.items():
    ok=0; fails=[]; g=h=0
    for n,p,q in semis:
        f=(p+q)//2; b=(q-p)//2
        target={'f':f,'b':b,'d':f-csqrt(n)}[t]
        try: v=fn(n)
        except Exception: v=None
        if v==target:
            ok+=1
            if n in given: g+=1
            if n in hold: h+=1
        else:
            if len(fails)<6: fails.append((n,v,target))
    print(f"{name:40s} given {g}/5 hold {h}/10  all {ok}/{len(semis)} ({100*ok/len(semis):.1f}%)  first fails {fails}")

print("\n== best-generaliserende treffers (hold 7..10/10) ==")
def gcd(a,b): return math.gcd(a,b)
def dsum7(x):
    s=0;x=abs(x)
    while x: s+=x%7; x//=7
    return s
G={
 'b: dsum(gcd(n^2,45)) + isqrt(3n) - 14  [hold 10/10]': ('b', lambda n: dsum(gcd(n*n,45))+isqrt(3*n)-14),
 'f: gcd(n,3) + isqrt(3n) - 5          [hold 7/10]': ('f', lambda n: gcd(n,3)+isqrt(3*n)-5),
 'q-p: gcd(9,n+2) * gcd(400,n-9)       [hold 8/10]': ('qp', lambda n: gcd(9,n+2)*gcd(400,n-9)),
 'f-csqrt: (-(csqrt(n)+tri(n))) mod 4  [hold 8/10]': ('d', lambda n: (-(csqrt(n)+tri(n)))%4),
 'q: n // dsum7(gcd(n,15))             [hold 7/10]': ('q', lambda n: n//dsum7(gcd(n,15))),
 'f: ceil(sqrt(n)) + ((-(csqrt(n)+tri(n))) mod 4)': ('f', lambda n: csqrt(n)+((-(csqrt(n)+tri(n)))%4)),
}
for name,(t,fn) in G.items():
    ok=0; fails=[]; g=h=0
    for n,p,q in semis:
        f=(p+q)//2; b=(q-p)//2
        target={'f':f,'b':b,'d':f-csqrt(n),'qp':q-p,'q':q}[t]
        try: v=fn(n)
        except Exception: v=None
        if v==target:
            ok+=1
            if n in given: g+=1
            if n in hold: h+=1
        else:
            if len(fails)<5: fails.append((n,v,target))
    print(f"{name:52s} given {g}/5 hold {h}/10  all {ok}/{len(semis)} ({100*ok/len(semis):.1f}%)  first fails {fails}")
