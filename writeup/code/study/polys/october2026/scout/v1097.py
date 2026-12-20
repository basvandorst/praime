from sympy import Matrix, Rational
from gmpy2 import is_prime
d=9699690
I=[35969, 231529, 417293, 590131, 2268443, 2612881, 5330953, 6110567, 6248609, 6279941, 8691751, 9147007, 11245021]
B=len(I)
M=Matrix(B,B,lambda m,j:(m+j)%B)
e=M.solve(Matrix(I))
def f(n):
    m=(n-n%10)//10
    return d*(n%10)+sum(e[j]*((m+j)%B) for j in range(B))
vals=[f(n) for n in range(10*B)]
print('all integer',all(v.q==1 for v in vals),'all prime',all(is_prime(int(v)) for v in vals),'distinct',len(set(vals)),'range 0..',10*B-1)
print('e_j =',[str(x) for x in e])
print('f(n) = 9699690*(n mod 10) + sum_j e_j*(((n - n mod 10)/10 + j) mod 13)')
