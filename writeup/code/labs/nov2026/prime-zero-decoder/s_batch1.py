from harness import *
P=lambda ps,i,k: int(ps[i-k]) if i>=k else None
def g(f):
    def h(p,i,ps):
        try: return f(p,i,ps)
        except TypeError: return None
    return h
print("--- angle 1: previous primes (q = previous prime, r = the one before)")
run("S1a 2p - q (mirror previous prime)",g(lambda p,i,ps:2*p-P(ps,i,1)))
run("S1b p + q - r",g(lambda p,i,ps:p+P(ps,i,1)-P(ps,i,2)))
run("S1c p + 2(p - q)",g(lambda p,i,ps:p+2*(p-P(ps,i,1))))
run("S1d p + q + r (odd sum of three)",g(lambda p,i,ps:p+P(ps,i,1)+P(ps,i,2)))
run("S1e p*q + 2",g(lambda p,i,ps:p*P(ps,i,1)+2))
run("S1f p + previous gap * next primorial 30",g(lambda p,i,ps:p+30*(p-P(ps,i,1))))
print("--- angle 2: forms with restricted prime factors (cyclotomic)")
run("S3a (p^2+1)/2",lambda p,i,ps:(p*p+1)//2)
run("S3b (p^4+1)/2",lambda p,i,ps:(p**4+1)//2)
run("S3c (p^16+1)/2",lambda p,i,ps:(p**16+1)//2)
run("S3d (p^7-1)/(p-1)",lambda p,i,ps:(p**7-1)//(p-1))
run("S3e (p^p_small-1)/(p-1), exponent 23",lambda p,i,ps:(p**23-1)//(p-1))
run("S3f p^2 - p + 41 (Euler shape on primes)",lambda p,i,ps:p*p-p+41)
run("S3g p^2 + p + 3399714628553118047 (Jacobson-Williams D)",lambda p,i,ps:p*p+p+3399714628553118047)
