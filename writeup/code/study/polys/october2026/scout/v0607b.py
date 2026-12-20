import sys; sys.set_int_max_str_digits(0)
for B in (60,61):
    A=2*B+1
    p=10**A-10**B-1
    out=[]
    for k in range(2,40):
        q=str(p**k);m=sorted(set('0123456789')-set(q))
        if m: out.append((k,''.join(m)))
    print(B,out)
