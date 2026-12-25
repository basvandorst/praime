# Real candidate-free locator, m=2: next prime after p = first odd y>p where parity of pi flips.
# Engine: parity.c (lattice counts, no sieve of the range). Check: sympy.nextprime.
import subprocess, sys, time, sympy
def par(y):
    out = subprocess.run(["./parity","pi",str(y)],capture_output=True,text=True).stdout
    return int(out.split("mod 2 =")[1].split()[0]), int(out.split("ops=")[1].split()[0])
x0=int(float(sys.argv[1])); n=int(sys.argv[2])
p=sympy.nextprime(x0); bad=0; Q=0; OPS=0; t=time.time()
for _ in range(n):
    b0,o=par(p); OPS+=o; Q+=1
    y=p
    while True:
        y+=2; b,o=par(y); OPS+=o; Q+=1
        if b!=b0: break
    q=sympy.nextprime(p)
    if y!=q: bad+=1
    p=q
print("x0=%g primes=%d wrong=%d queries/prime=%.2f ops/prime=%.3g ops/query=%.3g sec/prime=%.2f"%(x0,n,bad,Q/n,OPS/n,OPS/Q,(time.time()-t)/n))
