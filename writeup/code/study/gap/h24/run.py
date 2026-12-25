import subprocess, sys, time, gmpy2, json
x0=int(sys.argv[1]); n=int(sys.argv[2]); zs=[int(z) for z in sys.argv[3].split(',')]
res={}
for z in zs:
    p=int(gmpy2.next_prime(x0)); start=p; wrong=0; Q=0; OPS=0; t0=time.time()
    for i in range(n):
        out=subprocess.run(['./winpar','next',str(p),str(z)],capture_output=True,text=True).stdout
        q=int(out.split('=')[1].split()[0]); Q+=int(out.split('queries=')[1].split()[0]); OPS+=int(out.split('ops=')[1].split()[0])
        if q!=int(gmpy2.next_prime(p)): wrong+=1
        p=q
    dt=time.time()-t0; G=p-start
    res[z]=dict(primes=n,wrong=wrong,sumgap=G,meangap=G/n,queries_per_prime=Q/n,queries_per_gap=Q/G,ops_per_prime=OPS/n,s_per_prime=dt/n,frac_prime=n/Q,last=p)
    print(z,json.dumps(res[z]),flush=True)
json.dump(res,open(f'res_{sys.argv[1]}.json','w'),indent=1)
