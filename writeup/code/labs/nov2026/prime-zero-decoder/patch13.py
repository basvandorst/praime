import sys,math
sys.path.insert(0,"/tmp/claude-1000/-home-bas-praime/67f6a8f5-127c-4edb-b7cd-db53b12e74ae/scratchpad/night")
from lreal import kron
f=sys.argv[1]; TOPH=float(sys.argv[2])
t=open(f,encoding='utf-8').read()
nd="/tmp/claude-1000/-home-bas-praime/67f6a8f5-127c-4edb-b7cd-db53b12e74ae/scratchpad/night/"
def tab(path):
    z=[float(x) for x in open(path) if float(x)<=TOPH]
    return "["+",".join(("%.3f"%x).rstrip("0").rstrip(".") for x in z)+"]",len(z)
parts=[];tot=0
for d in (-3,12,8,-8,24,-24):
    s_,n=tab(nd+f"zeros_d{d}.txt"); tot+=n
    parts.append(f'{{d:{d},z:{s_},ch:[{",".join(str(kron(d,m)) for m in range(24))}]}}')
def rep(a,b):
    global t
    assert t.count(a)==1,(t.count(a),a[:60]); t=t.replace(a,b)
i=t.index('["Left-sample formula with a second zero set"'); j=t.index('"riemann-class",""]',i)+len('"riemann-class",""]')
t=t[:j]+''',
["Left-sample formula with eight zero sets","as 135 with all eight real Dirichlet characters mod 24: the numbers 6k ± 1 fall into 8 classes mod 24, each with candidates 24 apart, and the zeros of ζ and of the seven real L-functions with conductors 3, 4, 8, 8, 12, 24, 24 separate the classes; zeros with γ ≤ 0.02·πx suffice (0.033·πx below 4000; tables built in up to height __TOPH__; it starts from the primes below __LO24__)","riemann-mod24",""]'''.replace("__TOPH__",str(int(TOPH)))+t[j:]
rep("const twoStates=new Map();","""const L24=[{d:1,z:null,ch:[%s]},{d:-4,z:LCHI4,ch:[%s]},%s];
const L24TOP=%d,m24States=new Map();
function riemannMod24(p,S,K){
 if(!K)return null;if(p<2)return 2;
 const key=S+"|"+K;let st=m24States.get(key);
 if(!st){if(m24States.size>40)m24States.clear();const lo=Math.max(__LO24__,S);let c=lo;while(c%%6!==1&&c%%6!==5)c++;
   st={lo,c,G:zetaZeros(K),K,val:new Map(),truth:new Map(),E:new Map(),gmax:Math.min(zetaZeros(K)[K-1],L24TOP)};m24States.set(key,st);}
 const fill=m=>{if(m<st.lo){let v=st.truth.get(m);if(v===undefined){v=lamOf(m);st.truth.set(m,v);}return v;}const v=st.val.get(m);return v===undefined?3:v;};
 const omAt=x=>Math.min((x<4000?0.033:0.02)*Math.PI,st.gmax/x);
 const classes=x=>{let e=st.E.get(x);if(e)return e;const om=omAt(x),T=om*x,L=Math.log(x),rx=Math.sqrt(x),ev=[];
   for(const ch of L24){const Z=ch.z||st.G,lim=ch.z?Z.length:st.K;let sz=0;for(let i=0;i<lim&&Z[i]<=T;i++)sz+=Math.cos(Z[i]*L);
     let v=(Math.PI/om)*((ch.d===1?1:0)-2*sz/rx);
     for(const q of [2,3]){for(let m=q;m<x+1500;m*=q){if(m>x-1500&&ch.ch[m%%24]!==0)v-=ch.ch[m%%24]*Math.log(q)*decR(x,m,om);}}
     ev.push(v);}
   e=new Float64Array(24);for(let c=1;c<24;c++){if(c%%2===0||c%%3===0)continue;let a=0;for(let i=0;i<8;i++)a+=L24[i].ch[c]*ev[i];e[c]=a/8;}
   st.E.set(x,e);if(st.E.size>6000)st.E.clear();return e;};
 const step=()=>{
   const c=st.c,root=powerRoot(c);st.c+=c%%6===1?4:2;
   if(root){st.val.set(c,root<st.lo?lamOf(root):(st.val.get(root)||0));return;}
   const U=6,cl=c%%24,M=[],row=new Float64Array(U);for(let i=0;i<U;i++)M.push(new Float64Array(U+1));
   for(let d=1;d<=16;d++){const x=c-6*d,om=omAt(x);let r=classes(x)[cl];
     let m0=x-1500;m0+=((cl-m0)%%24+24)%%24;
     for(let m=Math.max(m0,cl);m<=x+1500;m+=24){if(m>=c&&m<c+24*U)continue;const f=fill(m);if(f!==0)r-=f*decR(x,m,om);}
     for(let j=0;j<U;j++){row[j]=decR(x,c+24*j,om);r-=3*row[j];}
     for(let j=0;j<U;j++){M[j][U]+=row[j]*r;for(let k2=0;k2<U;k2++)M[j][k2]+=row[j]*row[k2];}}
   for(let j=0;j<U;j++)M[j][j]+=0.03;
   for(let i=0;i<U;i++){let piv=i;for(let r2=i+1;r2<U;r2++)if(Math.abs(M[r2][i])>Math.abs(M[piv][i]))piv=r2;[M[i],M[piv]]=[M[piv],M[i]];
     for(let r2=i+1;r2<U;r2++){const fct=M[r2][i]/M[i][i];for(let k2=i;k2<=U;k2++)M[r2][k2]-=fct*M[i][k2];}}
   const v=new Float64Array(U);for(let i=U-1;i>=0;i--){let acc=M[i][U];for(let k2=i+1;k2<U;k2++)acc-=M[i][k2]*v[k2];v[i]=acc/M[i][i];}
   st.val.set(c,3+v[0]>0.5*Math.log(c)?Math.log(c):0);
 };
 for(let n=p+1;n<=p+400;n++){
   if(n<st.lo){if(lamOf(n)===Math.log(n))return n;continue;}
   if(n%%6!==1&&n%%6!==5)continue;
   while(st.c<=n)step();
   if(st.val.get(n)&&!powerRoot(n))return n;
 }
 return null;
}
const twoStates=new Map();"""%(",".join(str(kron(1,m)) for m in range(24)),",".join(str(kron(-4,m)) for m in range(24)),",".join(parts),int(TOPH)))
rep(''' case "riemann-class": y=riemannClass(p,S,zeroCount());break;
''',''' case "riemann-class": y=riemannClass(p,S,zeroCount());break;
 case "riemann-mod24": y=riemannMod24(p,S,zeroCount());break;
''')
rep('''"riemann-left","riemann-class"]''','''"riemann-left","riemann-class","riemann-mod24"]''')
open(f,'w',encoding='utf-8').write(t)
print(tot,"zeros in the six new tables; page size",len(t.encode()))
