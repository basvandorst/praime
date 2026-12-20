import gmpy2
def ds(x): return sum(map(int,str(x)))
e=82589933
s=gmpy2.digits(gmpy2.mpz(2)**e-1); k=len(s)
L=int(s[-12:]); hi=s[:-12]; H=sum(hi.count(c)*int(c) for c in '123456789')
assert L>9*k
gens=[u for u in range(1,9*k+1) if u<=L and u==H+ds(L-u)] if False else [u for u in range(H,H+12*9+1) if u==H+ds(L-u)]
print('digits',k,'H',H,'L',L,'generators found:',gens)
