from sympy import factorint, integer_nthroot
def reps(N):
    r=[]
    for a in range(1,200):
        if N%a: continue
        b,ex=integer_nthroot(N//a,a)
        if ex: r.append((a,b))
    return r
for N in [344373768, 2**75*3**40*5**96]:
    print(N if N<10**12 else 'E', factorint(N), reps(N))
