import math
g=0.5772156649
def tau_b(y): return y**(1.5379*math.log(2)/math.log(math.log(y)))
def ab_b(y): return math.exp(g)*math.log(math.log(y))+0.6483/math.log(math.log(y))
def ratio(x):
    S=x*ab_b(x); T=tau_b(x); return tau_b(S)*T*ab_b(T)/x
x=120000.0; worst=0; first=None
while x<1e9:
    r=ratio(x)
    if r<1 and first is None: first=x
    if first and r>=1: print('NON-MONOTONE at',x)
    if first: worst=max(worst,r)
    x*=1.0005
print('bound<x first at x~%.0f, max ratio afterwards up to 1e9: %.4f'%(first,worst))
print('x prime case: 3*tau(x+1) <= 6*sqrt(x+1) < x for x>=40')
