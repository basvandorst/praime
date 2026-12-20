import gmpy2, sys
sys.set_int_max_str_digits(0)
k=int(sys.argv[1])
def R(n): return int(str(n)[::-1])
for a in range(1,k):
    p=1+10**a+10**k+10**(2*k-a)+10**(2*k)
    if gmpy2.is_prime(p,2):
        print("a",a,flush=True)
        print("k",k,"a",a,"digits",len(str(p)),"R(p)==p",R(p)==p,"p^2==R(R(p)^2)",p*p==R(R(p)**2)); break
