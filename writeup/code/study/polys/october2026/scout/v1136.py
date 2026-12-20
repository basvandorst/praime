from sympy import divisor_count, divisor_sigma, isprime, factorint
for k in [1,2,4,8,16]:
    p=2**k+1
    print("k",k,"p=2^k+1 prime:",isprime(p) if k<16 else "F16 composite (factor 825753601 divides: %s)"%((2**65536+1)%825753601==0),
          "d(p-1)=",k+1,isprime(k+1),"sigma(p-1)=",2**(k+1)-1,isprime(2**(k+1)-1))
# equivalence check for all primes < 2*10^5
bad=[p for p in __import__('sympy').primerange(2,200000) if isprime(divisor_count(p-1))!=isprime(divisor_sigma(p-1))]
print("counterexamples to F prime <=> G prime below 2e5:",bad)
q=[p for p in __import__('sympy').primerange(2,200000) if isprime(divisor_count(p-1))]
print("q_n below 2e5:",q,[int(divisor_count(p-1)) for p in q])
