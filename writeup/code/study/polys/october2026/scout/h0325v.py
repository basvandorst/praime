import gmpy2
from gmpy2 import mpz
P=mpz(1); p=2
while p<=7723: P*=p; p=int(gmpy2.next_prime(p))
k=10**21+1245; y=k*P+1; d=12486
x=d+1; A=(y-1)//d-1; B=x-A
p=[mpz(1)]
for i in range(3): p.append(A*p[-1]+B)
print('chain',p[1]==x,p[2]==y,(y-1)%d==0)
z=p[3]
print('x prime',gmpy2.is_prime(x),'y bpsw',gmpy2.is_bpsw_prp(y),'z bpsw',gmpy2.is_bpsw_prp(z),'z mr(base 2,5,7)',all(gmpy2.is_strong_prp(z,b) for b in (2,5,7)))
Z=x*y*z; print('digits x,y,z,Z',len(str(x)),len(str(y)),len(str(z)),len(str(Z)), 'distinct', len({x,y,z})==3)
print('B =',B)
