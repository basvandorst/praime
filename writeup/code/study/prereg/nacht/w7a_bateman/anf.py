import sys,subprocess
def eps(co,m):
    s=subprocess.run(['./bh','dump',str(m)]+co,capture_output=True,text=True).stdout.strip()
    return s
def anf_deg(s,m):
    a=[1 if c=='-' else 0 for c in s]
    for i in range(m):
        b=1<<i
        for x in range(1<<m):
            if x&b: a[x]^=a[x^b]
    return max((bin(x).count('1') for x in range(1<<m) if a[x]),default=-1), a
if __name__=='__main__':
    co=sys.argv[1].split(); 
    for m in range(2,int(sys.argv[2])+1):
        s=eps(co,m)
        if '0' in s: print(m,'nonsqfree present',s.count('0')); continue
        d,a=anf_deg(s,m)
        print(m,'anf degree',d, 'mean', (s.count('+')-s.count('-'))/len(s))
