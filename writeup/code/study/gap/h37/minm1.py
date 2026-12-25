# For M <= 60: minimal |u| with u != 0 mod M and u^2 = 0 mod M (the forced size of m_1 = f(p) mod M).
res = []
for M in range(2, 61):
    us = [u for u in range(1, M) if (u*u) % M == 0]
    if us:
        res.append((M, min(min(u, M-u) for u in us)))
print(res)
