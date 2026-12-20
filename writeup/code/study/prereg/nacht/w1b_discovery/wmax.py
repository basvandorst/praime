from lib import load
import math
for n in range(10, 22):
    W = load('W', n); I = W[0]
    top = sorted(range(1, len(W)), key=lambda w: -abs(W[w]))[:6]
    print(n, I, ['%d:%d(%s)' % (w, W[w], bin(w)[2:]) for w in top], 'max/sqrtI %.2f' % (abs(W[top[0]]) / math.sqrt(I)))
