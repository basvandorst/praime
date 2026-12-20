from lib import *
hs=[1,2,3,4,5,6,7,8,9,0b1011,0b1101,16,0b10001,0b10101,32,64,0b1000001]
print('n',' '.join(bin(h)[2:] for h in hs))
for n in range(4,23):
    C=load('C',n)
    print(n,[C[h] if h<(1<<n) else None for h in hs], round(2**(n/2)))
