from gf import Field, lam
K = Field(1)
bad = 0
for line in open('xcheck_c.txt'):
    s, v = line.split()
    f = [int(ch) for ch in reversed(s)]
    if lam(K, f) != int(v):
        bad += 1
print('mismatches', bad)
