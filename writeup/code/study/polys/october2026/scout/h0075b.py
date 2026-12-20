import gmpy2, itertools
c=[]
for delta,m in [(3,8),(2,6),(1,4),(0,2)]:
    for comb in itertools.combinations_with_replacement(range(110),delta):
        h=[9]*110
        for i in comb: h[i]-=1
        c.append('9'+''.join(map(str,h))+str(m))
c.sort()
for i,key in enumerate(c):
    half=key[:111]; m=key[111]
    s=half+m+half[::-1]
    if gmpy2.is_prime(int(s),50):
        assert len(s)==223 and sum(map(int,s))==2000 and s==s[::-1]
        print("rank",i,"of",len(c)); print(s); break
