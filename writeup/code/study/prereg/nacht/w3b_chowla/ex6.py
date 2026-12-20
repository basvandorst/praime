from lib import *
from fractions import Fraction
hs=[1,2,3,4,5,7,8,9,16,0b11111,1<<10]
for n in range(4,23):
    S=load('S',n)
    print(n,[S[h] if h<(1<<n) else None for h in hs])
