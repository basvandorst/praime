from sympy import isprime, nextprime
for p1 in [1309757957, 814442926307, 516821428572467, 1947120901401587]:
    ps=[p1]
    while len(ps)<12: ps.append(nextprime(ps[-1]))
    run=0
    for i,p in enumerate(ps,1):
        if isprime(p+2**i): run+=1
        else: break
    gaps=[b-a for a,b in zip(ps,ps[1:])][:run]
    print(p1,'run',run,'gaps',gaps,'p1 mod 3,5,7:',p1%3,p1%5,p1%7)
