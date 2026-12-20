import gmpy2
def pal(half,m): s=''.join(map(str,half)); return int(s+str(m)+s[::-1])
cands=[]
for k in range(1,111):
    h=[7]+[9]*110; h[k]=8; cands.append((h,8))
cands.append(([7]+[9]*110,6))
for h,m in cands:
    N=pal(h,m); s=str(N)
    assert len(s)==223 and sum(map(int,s))==2000 and s==s[::-1]
    if gmpy2.is_prime(N,50):
        print("first prime: half pos of 8 =", h.index(8) if 8 in h else None, "middle",m); print(s); break
else: print("none with leading 7")
