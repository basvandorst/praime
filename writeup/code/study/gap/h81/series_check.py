from mpmath import mp, mpf, taylor, quad, sqrt, nsum, inf, binomial
mp.dps = 25
# c_n = coefficient of e^n in P(e) = sum_i (-1)^(i+1) |b_i| |b_(n-i)| i!(n-i)!/(n+1)!, b_i = binomial(1/2, i)
def c(n):
    s = mpf(0)
    for i in range(1, n):
        bi = abs(binomial(mpf(1)/2, i)); bj = abs(binomial(mpf(1)/2, n-i))
        s += (-1)**(i+1)*bi*bj*mp.factorial(i)*mp.factorial(n-i)/mp.factorial(n+1)
    return s
print([c(n) for n in range(2,9)])
print("check 1/24,0,1/384,0,3/5120,0,143/688128:", mpf(1)/24, mpf(1)/384, mpf(3)/5120, mpf(143)/688128)
I8 = mpf(8)**(mpf(2)/3)*nsum(lambda n: c(int(n))/(n-mpf(2)/3), [2, inf])
print("I8 series", I8, "direct 0.12875667370360117270598678685118")
