# Real locator: parity from lattice counts (parity.c) queried only at offsets coprime to 31#; checked with sympy.nextprime.
import subprocess, sys, time, math, sympy
P = [2,3,5,7,11,13,17,19,23,29,31]; M = math.prod(P)
def par(y):
    out = subprocess.run(["./parity","pi",str(y)],capture_output=True,text=True).stdout
    return int(out.split("mod 2 =")[1].split()[0]), int(out.split("ops=")[1].split()[0])
x0=int(float(sys.argv[1])); n=int(sys.argv[2]); z=int(sys.argv[3]); PP=[l for l in P if l<=z]; MM=math.prod(PP)
p=sympy.nextprime(x0); bad=0; Q=0; OPS=0; t=time.time()
for _ in range(n):
    b0,o=par(p); OPS+=o; Q+=1; r=p%MM; d=0
    while True:
        d+=1
        if any((r+d)%l==0 for l in PP): continue
        b,o=par(p+d); OPS+=o; Q+=1
        if b!=b0: break
    q=sympy.nextprime(p)
    if p+d!=q: bad+=1
    p=q
print("x0=%g z=%d primes=%d wrong=%d queries/prime=%.2f ops/prime=%.3g sec/prime=%.2f"%(x0,z,n,bad,Q/n,OPS/n,(time.time()-t)/n))
