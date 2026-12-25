import numpy as np, sympy, math
Z = np.loadtxt('/home/bas/praime/writeup/data/riemann/odlyzko_zeros1.txt')  # 100000 zeros, gamma <= 74920.8
def A_zeros(y, T, sigma):
    """smoothed sum_n Lambda(n)/sqrt(n) * gauss_sigma(log n - log y) from zeros gamma<=T (arch term dropped)"""
    y = np.asarray(y, float); L = np.log(y)
    g = Z[Z <= T]; wgt = np.exp(-0.5*(sigma*g)**2)
    out = np.empty(len(L))
    for i in range(0, len(L), 16):
        out[i:i+16] = np.cos(np.outer(L[i:i+16], g)) @ wgt
    return 2*np.cosh(L/2)*math.exp(sigma**2/8) - 2*out
def A_direct(y, sigma):
    out = []
    for yy in np.atleast_1d(y):
        L = math.log(yy); lo = int(yy*math.exp(-8*sigma)); hi = int(yy*math.exp(8*sigma))+1; s = 0.0
        for n in range(max(2, lo), hi+1):
            f = sympy.factorint(n)
            if len(f) == 1:
                q = list(f)[0]; s += math.log(q)/math.sqrt(n)*math.exp(-0.5*((math.log(n)-L)/sigma)**2)/(sigma*math.sqrt(2*math.pi))
        out.append(s)
    return np.array(out)
def B_zeros(y, T, sigma):
    """normalised: ~ sum over primes n of exp(-(log n - log y)^2/(2 sigma^2))"""
    y = np.asarray(y, float)
    return A_zeros(y, T, sigma)*np.sqrt(y)/np.log(y)   # A_zeros here is density*sigma*sqrt(2pi) already? see note
