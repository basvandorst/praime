import sys
from gapcmp import parse, chi
a=parse(sys.argv[1]);b=parse(sys.argv[2])
edges=list(range(2,60,2))+list(range(60,200,10))+[200,260,350,100000]
print('chi2(model a as data vs b) %.2f'%chi(a['hist'],b['hist'],edges)[0])
