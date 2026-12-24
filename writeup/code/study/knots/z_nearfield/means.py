import numpy as np, math
d = np.load('prime_side_sig0.25.npz'); ms = d['ms']; SW = d['S_W']; SS = d['S_sharp']; Pbar = 11623.0; r = ms/Pbar
edges = [0.3,0.4,0.5,0.7,0.9,1.1,1.4,1.8,2.2,2.8,3.5,4.5,5.5,7.0]
print('mean of S over all odd non-square m per bin (W window | sharp cell), with s.e.')
for a, b in zip(edges[:-1], edges[1:]):
    s = (r >= a) & (r < b); n = s.sum()
    print('[%4.2f,%4.2f) %6d  W: %6.2f (%4.2f)   sharp: %6.2f (%4.2f)' % (a, b, n, SW[s].mean(), SW[s].std()/math.sqrt(n), SS[s].mean(), SS[s].std()/math.sqrt(n)))
s = (r >= 0.3) & (r < 7); print('all [0.3,7): W %.3f (%.3f)  sharp %.3f (%.3f)' % (SW[s].mean(), SW[s].std()/math.sqrt(s.sum()), SS[s].mean(), SS[s].std()/math.sqrt(s.sum())))
