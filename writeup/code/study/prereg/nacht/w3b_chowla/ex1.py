from lib import *
import math
for n in range(4,23):
    C=load('C',n); N=1<<n
    vals=[(abs(C[h]),h) for h in range(1,N)]
    vals.sort(reverse=True)
    s2=sum(C[h]*C[h] for h in range(1,N))/(N-1)
    print(n,'C0',C[0],'rms/2^(n/2)',round(math.sqrt(s2)/2**(n/2),4),'top',[(C[h],bin(h)[2:]) for _,h in vals[:4]])
