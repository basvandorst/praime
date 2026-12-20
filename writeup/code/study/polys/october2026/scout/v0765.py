from itertools import permutations
B=10**45
sols={}
for p,q,r,s in permutations([2,3,5,7]):
    if r>s: continue
    key=(p,q,r,s); sols[key]=[]
    pw={}; a=1; x=p
    while x<B: pw[x]=a; x*=p; a+=1
    b=1
    while q**b<B:
        c=1
        while q**b+r**c*s<B:
            d=1
            while (v:=q**b+r**c*s**d)<B:
                if v in pw: sols[key].append((pw[v],b,c,d))
                d+=1
            c+=1
        b+=1
for k,v in sols.items(): print(k,v)
