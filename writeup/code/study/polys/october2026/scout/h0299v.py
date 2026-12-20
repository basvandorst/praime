from sympy import isprime, factorint
p=35014031359; seq=[p]
for _ in range(14):
    f=max(factorint(3*seq[-1]+1)); seq.append(f)
print(seq)
run=1
for i in range(len(seq)-1):
    if seq[i+1]>seq[i]: run+=1
    else: break
print("initial increasing run",run, all(isprime(x) for x in seq[:run]))
q=(p+1)//2
print("predecessor check (2p-1)/3 prime?", (2*p-1)%3==0 and isprime((2*p-1)//3))
