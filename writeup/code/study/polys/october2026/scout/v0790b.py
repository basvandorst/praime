import gmpy2
E=1011111213144615510416116512913814372153298167
print('E prime', gmpy2.is_prime(E))
pr=[]
for line in open('/tmp/prime/scout/v0790_below.txt'):
    v=int(line.strip())
    if v%2 and v%5 and gmpy2.is_prime(v): pr.append(v)
pr.sort(); print(len(pr), pr[:3])
