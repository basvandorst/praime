import sys
from modfind import findM
from feat import name
for spec in sys.argv[1:]:
    co=spec.split(',')
    M=findM(co,[6,7],maxd=5)
    print(spec,'M=',name(M) if M else None)
