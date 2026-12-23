"""Solve  off(2n-3)/D(2n-3) = off(2n-2)/D(2n-2)  for W_4 in terms of W_0..W_3 (general n, symbols), then test on exact data."""
from sympy import symbols, solve, simplify, factor, expand, Rational
q, n = symbols('q n', positive=True)
W0, W1, W2, W3, W4 = symbols('W0 W1 W2 W3 W4')
I = symbols('I')
C1 = W0 + W1; C2 = C1 + W2; C3 = C2 + W3; C4 = C3 + W4
# d = 2n-2: C*(2n-2) = q^(n-1) W0, C*(2n-3) = q^(n-2) C1, C*(2n-4) = q^(n-3) C2, C*(2n-5) = q^(n-4) C3
off2 = (q**(n-1)*W0 - q**(n-2)*C1) - q*(q**(n-3)*C2 - q**(n-4)*C3)
D2 = I * (q**(2*n-2) - q**(2*n-3) - q**(n-2) + q**(n-3))
off3 = (q**(n-2)*C1 - q**(n-3)*C2) - q*(q**(n-4)*C3 - q**(n-5)*C4)
D3 = I * (q**(2*n-3) - q**(2*n-4) - q**(n-3) + q**(n-4))
sol = solve(off3/D3 - off2/D2, W4)[0]
print('W4 =', factor(simplify(sol)))
data = {(3,5):(48,[2256,-144,6480,-1008,17712]), (3,7):(312,[97032,-936,289224,-6408,856872]), (3,6):(116,[13340,-300,39420,-1772,115644]),
        (3,8):(810,[655290,-2130,1961610,-16098,5855706]), (5,5):(624,[388752,-3120,1931280,-56880,9450000]), (7,5):(3360,[11286240,-23520,78862560,-729120,548086560]),
        (5,4):(150,[22350,-570,109470,-6570,None])}
for (qq,nn),(II,W) in data.items():
    if W[4] is None: continue
    v = sol.subs({q:qq,n:nn,I:II,W0:W[0],W1:W[1],W2:W[2],W3:W[3]})
    print('q=%d n=%d: relation gives W4 = %s, actual %d  %s' % (qq,nn,v,W[4],'PASS' if v==W[4] else 'FAIL'))
