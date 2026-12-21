import sys,re
f=sys.argv[1]
t=open(f,encoding='utf-8').read()
nd="/tmp/claude-1000/-home-bas-praime/67f6a8f5-127c-4edb-b7cd-db53b12e74ae/scratchpad/night/"
B36="0123456789abcdefghijklmnopqrstuvwxyz"
def b36(n):
    s=""
    while True:
        s=B36[n%36]+s; n//=36
        if n==0: return s
def pack(path,top):
    z=[round(float(x)*1000) for x in open(path) if float(x)<=top]
    out=[];prev=0
    for v in z: out.append(b36(v-prev)); prev=v
    return ",".join(out),len(z)
def rep(a,b,count=1):
    global t
    assert t.count(a)==count,(t.count(a),a[:60]); t=t.replace(a,b)
# LCHI4
m=re.search(r"const LCHI4=\[[^\]]*\];",t); s4,n4=pack(nd+"zeros_chi4.txt",3300)
t=t[:m.start()]+'const unpackZeros=s=>{let a=0;return s.split(",").map(x=>(a+=parseInt(x,36))/1000);};\nconst LCHI4=unpackZeros("'+s4+'");'+t[m.end():]
tot=0
for d in (-3,12,8,-8,24,-24):
    m=re.search(r"\{d:%d,z:\[[^\]]*\],"%d,t); sd,n=pack(nd+f"zeros_d{d}.txt",2198); tot+=n
    t=t[:m.start()]+'{d:%d,z:unpackZeros("%s"),'%(d,sd)+t[m.end():]
rep("const L24TOP=1050,","const L24TOP=2198,")
rep("tables built in up to height 1050","tables built in up to height 2198")
open(f,'w',encoding='utf-8').write(t)
print(n4,"+",tot,"zeros packed; page size",len(t.encode()))
