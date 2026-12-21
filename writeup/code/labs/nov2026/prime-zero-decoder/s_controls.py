import random
from harness import *
random.seed(1)
run("C0 random integer in (p,2p]",lambda p,i,ps: random.randrange(p+1,2*p))
run("C0b random coprime-30 in (p,2p]",lambda p,i,ps: next(y for y in iter(lambda:random.randrange(p+1,2*p),None) if math.gcd(y,30)==1))
run("C2 p+6",lambda p,i,ps:p+6)
run("C4 p+210",lambda p,i,ps:p+210)
run("C5 p+30030",lambda p,i,ps:p+30030)
run("C6 2p+1",lambda p,i,ps:2*p+1)
run("C7 n^2+n+41 at n=index",lambda p,i,ps:(i+400)*(i+400)+(i+400)+41)
run("C8 p^2+p+1",lambda p,i,ps:p*p+p+1)
