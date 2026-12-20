# Family searches: closed-form algebra, no prime factorization
from math import isqrt, gcd
from fractions import Fraction as F
from itertools import product
X=[15,21,39,55,57]; Y=[4,5,8,8,11]
hits=[]
def ok(f):
    try: return all(f(x)==y for x,y in zip(X,Y))
    except Exception: return False
# 1) floor((a n^2 + b n + c)/d) and round variants
R=range(-60,61)
print("== floor((a n + b)/d)")
for a in range(-30,31):
  for b in range(-200,201):
    for d in range(1,80):
      if ok(lambda n:(a*n+b)//d): print(f"floor(({a}n+{b})/{d})")
print("== floor((a n^2 + b n + c)/d), small")
cnt=0
for a in range(-20,21):
  if a==0: continue
  for b in range(-300,301):
    for d in [1,2,3,4,5,6,7,8,9,10,12,15,16,20,24,25,30,32,40,48,50,60,64,80,96,100,120,128,160,200,240,256,300,320,400,480,500,512,600,640,800,1000,1024]:
      # choose c so that first point fits, then check
      for c in range(-(d-1), d):
        base=a*15*15+b*15
        c0=4*d-base+c  # so that (base+c0)//d ==4 when 0<=c<d
        if ok(lambda n:(a*n*n+b*n+c0)//d):
          print(f"floor(({a}n^2+{b}n+{c0})/{d})"); cnt+=1
      if cnt>40: break
    if cnt>40: break
  if cnt>40: break
