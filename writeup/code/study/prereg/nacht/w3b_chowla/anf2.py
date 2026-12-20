import sys,subprocess,os,random
from anf import masks
def anf(T,n):
    for i,m in enumerate(masks(n)): T^=(T&m)<<(1<<i)
    return T
def popc(x): return bin(x).count('1')
random.seed(5)
for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
    subprocess.run(['./chow',str(n),'bits','anf_tmp.bin'],check=True,capture_output=True)
    d=open('anf_tmp.bin','rb').read(); N=1<<n
    Ts=[0,0,0,0]
    for bit in range(4):
        Ts[bit]=int.from_bytes(bytes(((d[i]>>bit)&1) for i in range(N))[::-1],'big') if False else None
    import array
    out=[]
    for bit,name in enumerate(['sqfree','mu=-1','lambda=-1','irred']):
        bits=bytearray(N//8 if N>=8 else 1)
        for i in range(N):
            if (d[i]>>bit)&1: bits[i>>3]|=1<<(i&7)
        T=int.from_bytes(bytes(bits),'little')
        A=anf(T,n); out.append(f'{name}:{popc(A)/N:.4f}(deg{A.bit_length() and max(popc(j) for j in [A.bit_length()-1])})')
    R=random.getrandbits(N)&random.getrandbits(N)
    out.append(f'rand1/4:{popc(anf(R,n))/N:.4f}')
    print(n,' '.join(out),flush=True)
os.remove('anf_tmp.bin')
