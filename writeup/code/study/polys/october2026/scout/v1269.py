from itertools import product
from sympy import isprime
# Z^2: any triangle with all three side lengths prime, vertices in box [-R,R]^2 ?
R=14
pts=[(x,y) for x in range(-R,R+1) for y in range(-R,R+1)]
def d2(a,b): return sum((u-v)**2 for u,v in zip(a,b))
import math
def isprimesq(n):
    r=math.isqrt(n); return r*r==n and isprime(r)
found=set()
O=(0,0)
for B in pts:
    if B==O: continue
    if not isprimesq(d2(O,B)): continue
    for Cc in pts:
        if Cc in (O,B): continue
        if isprimesq(d2(O,Cc)) and isprimesq(d2(B,Cc)):
            s=tuple(sorted((math.isqrt(d2(O,B)),math.isqrt(d2(O,Cc)),math.isqrt(d2(B,Cc)))))
            # exclude degenerate (collinear)
            if (B[0]*Cc[1]-B[1]*Cc[0])!=0: found.add(s)
print("Z^2 prime-sided nondegenerate triangles in box:",found)
# Z^3 realizations of 2-q-q via u=(1,b,c,d), w=(2,0,0,0)->needs q^2-1 = b^2+c^2+d^2
def sum3sq(n):
    while n%4==0 and n>0: n//=4
    return n%8!=7
for q in [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]:
    print(q, "2-q-q in Z^3 (q^2-1 sum of 3 squares):", sum3sq(q*q-1))
# explicit check 2-3-3 in Z^3 and 2-2-2 in Z^4
u=(1,2,2);w=(2,0,0)
print("2-3-3:",d2(u,(0,0,0)),d2(w,(0,0,0)),d2(u,w))
u=(1,1,1,1);v=(1,1,1,-1)
print("2-2-2 in Z^4:",d2(u,(0,)*4),d2(v,(0,)*4),d2(u,v))
# Z^4: is 2-31-31 embeddable? exhaustive: w norm 4 vectors in Z^4, u with |u|^2=961, u.w=2 -> u.(w) ; enumerate u with |u|^2=961
import itertools
sols=0
rng=range(-31,32)
for a in rng:
  for b in rng:
    if a*a+b*b>961: continue
    for c in rng:
      s=a*a+b*b+c*c
      if s>961: continue
      r=961-s; d=math.isqrt(r)
      if d*d!=r: continue
      for dd in {d,-d}:
        uu=(a,b,c,dd)
        # w candidates: +-2e_i and (+-1)^4
        ws=[tuple(2*(i==j)*sg for j in range(4)) for i in range(4) for sg in (1,-1)]+[t for t in itertools.product((1,-1),repeat=4)]
        for w in ws:
          if sum(x*y for x,y in zip(uu,w))==2: sols+=1
print("2-31-31 realizations in Z^4:",sols)
