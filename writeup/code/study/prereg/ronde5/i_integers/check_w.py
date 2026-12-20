import math, sys
sys.argv = [sys.argv[0], "6", "1", "/dev/null"] + sys.argv[1:]
exec(open("check_r.py").read().split("h = int(sys.argv[1])")[0])
GLX = [-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498, 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363]
GLW = [0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620, 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763]
def integ(hi, f, width=0.05):
    if hi <= 2: return 0.0
    u0, u1 = math.log(2), math.log(hi)
    n = max(1, math.ceil((u1 - u0) / width)); du = (u1 - u0) / n; tot = 0.0
    for i in range(n):
        c = u0 + (i + 0.5) * du
        for g in range(8):
            u = c + 0.5 * du * GLX[g]; t = math.exp(u)
            tot += GLW[g] * 0.5 * du * t * f(t)
    return tot
x = int(sys.argv[4]); var = int(sys.argv[5])
for h in [6, 14, 30]:
    U = x - h if var else x
    S = sing([0, h]); S3 = sing([0, h, 2 * h])
    L = math.log
    I = integ(U, lambda t: 1 / (L(t) * L(t + h)))
    W = lambda k: integ(U - k, lambda t: 1 / (L(t) * L(t + h) * L(t + k) * L(t + k + h)))
    s = 0.0
    for k in range(1, int(U - 2) + 1):
        if k == h: continue
        r = sing([0, h, k, k + h]) / (S * S)
        s += (r - 1) * W(k)
    core = 2 * s - W(0) - 2 * W(h)
    W3 = integ(U - h, lambda t: 1 / (L(t) * L(t + h) * L(t + 2 * h)))
    M = S * I
    print(h, x, var, "%.10g %.10g %.10g" % ((S * S * core + 2 * S3 * W3) / M, S * S * core / M, 2 * S3 * W3 / M))
