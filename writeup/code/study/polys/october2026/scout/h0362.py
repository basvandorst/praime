from sympy import factorint, isprime, nextprime, prevprime
a=[3,5,17,257,65537,4294967311,1229782942255939601,88962710886098567818446141338419231,255302062200114858892457591448999891874349780170241684791167583265041]
for i,x in enumerate(a[:8]):
    print(i,x,isprime(x),x.bit_length(), factorint(x-1, limit=10**6), [x%y for y in a[:i]])
from sympy import n_order, is_primitive_root, legendre_symbol
print('---')
for i,x in enumerate(a[:8]):
    print(i, [ (is_primitive_root(y,x) if y<x else None) for y in a[:i]], [legendre_symbol(y%x,x) for y in a[:i]], n_order(2,x)==x-1 if i>0 else '', (x-1)//n_order(2,x) if i>0 else '')
