from mpmath import mp, mpf, binomial, factorial
mp.dps = 25
def c(n):
    s = mpf(0)
    for i in range(1, n):
        s += (-1)**(i+1)*abs(binomial(mpf(1)/2, i))*abs(binomial(mpf(1)/2, n-i))*factorial(i)*factorial(n-i)/factorial(n+1)
    return s
S = mpf(0); w = mpf(8)**(mpf(2)/3)
for n in range(2, 401):
    S += c(n)/(n-mpf(2)/3)
    if n in (10, 50, 100, 200, 400): print(n, w*S)
print("direct 0.12875667370360117270598678685118")
