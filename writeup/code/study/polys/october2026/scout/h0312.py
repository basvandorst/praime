from sympy import isprime, nextprime
for variant in ("terms","both"):
    seq=[3,5]; sums=[]; used=set(seq)
    for _ in range(60):
        p=3
        while True:
            if p not in used and isprime(seq[-2]+seq[-1]+p) and (variant=="terms" or (seq[-2]+seq[-1]+p) not in used and p not in sums):
                break
            p=nextprime(p)
        s=seq[-2]+seq[-1]+p; seq.append(p); sums.append(s); used.add(p)
        if variant=="both": used.add(s)
    T=set(seq); S=sums
    both=sorted(T&set(S)); dupS=sorted({x for x in S if S.count(x)>1})
    print(variant, seq[:25]); print(" sums",S[:25]); print(" term&sum:",both[:10]," dup sums:",dupS[:10])
