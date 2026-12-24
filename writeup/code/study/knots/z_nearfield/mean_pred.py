# Prediction of the mean of S_m over odd non-square m in a bin from the square terms of the Polya Fourier expansion:
# sum_{n<=x} (n/p) = (sqrt p/pi) sum_k (k/p) sin(2 pi k x/p)/k  (p = 1 mod 4); k = j^2 coherent over p.
import numpy as np, math
d = np.load('prime_side_sig0.25.npz'); ms = d['ms']; SW = d['S_W']; SS = d['S_sharp']; ps = d['ps'].astype(float); W = d['W']; Ws = d['Ws']
Pbar = 11623.0; r = ms/Pbar
edges = [0.3,0.4,0.5,0.7,0.9,1.1,1.4,1.8,2.2,2.8,3.5,4.5,5.5,7.0]
J = 400
def pred(a, b, wt):
    tot = 0.0
    for j in range(1, J+1):
        k = j*j
        tot += (wt * np.sqrt(ps)/math.pi * (np.sin(2*math.pi*k*b/ps) - np.sin(2*math.pi*k*a/ps)) / k).sum()
    return tot
print('bin         n   measured W (se)   pred W   | measured sharp (se)  pred sharp     [pred = coherent square terms / #odd m in bin]')
for a, b in zip(edges[:-1], edges[1:]):
    s = (r >= a) & (r < b); n = s.sum(); A, B = a*Pbar, b*Pbar
    print('[%4.2f,%4.2f) %5d  %6.2f (%4.2f)  %7.2f  |  %6.2f (%4.2f)  %7.2f' % (a, b, n, SW[s].mean(), SW[s].std()/math.sqrt(n), pred(A, B, W)/n, SS[s].mean(), SS[s].std()/math.sqrt(n), pred(A, B, Ws)/n))
