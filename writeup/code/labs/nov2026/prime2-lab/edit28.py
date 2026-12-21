lx=open('lx.js').read()
tab=open('round6/depth_table.txt').read()
names=["depthrows","depth","fold","evenodd","xorlayers","raregap","hardsum"]
def rep(a,b,c=1):
    global lx
    assert lx.count(a)==c,(a[:70],lx.count(a)); lx=lx.replace(a,b)
rep('const LXN=["twinrows",','const LXN=['+",".join('"%s"'%n for n in names)+',"twinrows",')
rep('LXP=["twinrows",','LXP=["fold","twinrows",')
rep('const LXSC={"twinrows":0,','const LXSC={'+",".join('"%s":0'%n for n in names)+',"twinrows":0,')
rep('const LXM=["twinrows",','const LXM=['+",".join('"%s"'%n for n in names)+',"twinrows",')
helpers=r'''
const LXDT="@TAB@";
function lxFold(n,w){const M=Math.pow(2,w)-1;let v=0,t=n;while(t>0){const hi=Math.floor(t/(M+1));v+=t-hi*(M+1);t=hi;}while(v>M){const hi=Math.floor(v/(M+1));v=v-hi*(M+1)+hi;}return v===M?0:v;}
function lxPop(x){let c=0;while(x){x&=x-1;c++;}return c;}
function lxLog2Str(s){const k=Math.min(15,s.length);return Math.log2(Number(s.slice(0,k)))+(s.length-k)*Math.log2(10);}
function lxB(name,N,P,comp,out,hid,isP){const sh=out.sh={kind:name},par=out.parity=new Uint8Array(N+1),f=x=>x.toLocaleString("en-US");out.noexp=true;out.dw=1;
 if(name==="depthrows"){const rows=LXDT.split(";").map(r=>r?r.split(","):[]),Wm=Math.min(rows.length,N>=20000?200:N>=3000?128:64),sc=5,px=new Float32Array(N+1).fill(-1),py=new Float32Array(N+1),lab=new Array(N+1),ex=new Set(MEXP);let c=Wm+1,np=0,nm=0;const mers=[];
  const put=(n,x,y,k,t)=>{px[n]=x;py[n]=y;par[n]=k;lab[n]=t;};
  for(let w=2;w<=Wm;w++){const qs=rows[w-1];for(const q of qs){const b=lxLog2Str(q),isM=qs.length===1&&Math.abs(Math.log2(Number(q)+1)-w)<1e-9&&w<60||qs.length===1&&b>w-1e-6;np++;let n;if(isM){n=w;nm++;mers.push(w);}else{while(c<=N&&(ex.has(c)||c<=Wm))c++;if(c>N)break;n=c++;}put(n,b*sc,w*sc,isM?2:1,[w,q,b]);}}
  for(let i=0;i<Wm*sc*2&&c<=N;i++){while(c<=N&&ex.has(c))c++;if(c>N)break;put(c++,i/2+1.5,i/2+1.5,0,null);}
  hid(Wm*sc+4,Wm*sc+4,n=>px[n]<0?null:[px[n],py[n]]);out.dw=3;out.noexp=false;out.label=n=>lab[n]?(n<=Wm&&par[n]===2?n:lab[n][1].length>12?lab[n][1].slice(0,6)+"…":lab[n][1]):"";
  out.tipFull=n=>lab[n]?`<b>${lab[n][1]}</b> (${lab[n][2].toFixed(1)} bits) first shows in ${lab[n][0]} layers: it divides 2<sup>${lab[n][0]}</sup> − 1 and no smaller 2<sup>w</sup> − 1`:"the floor: as many layers as bits";Object.assign(sh,{Wm,np,nm,mers});}
 else if(name==="depth"){const Q=Math.min(N,140000),W=1400,H=800,dep=new Int32Array(Q+1),mb=Math.log2(Q);let np=0,full=0;const fl=[],fe=[];
  for(let q=3;q<=Q;q+=2){if(!isP(q))continue;let x=2,d=1;while(x!==1){x+=x;if(x>=q)x-=q;d++;}dep[q]=d;np++;if(d===q-1)full++;if(Math.pow(2,d)-1===q&&d<40)fl.push(q);else if(d%2===0&&Math.pow(2,d/2)+1===q)fe.push(q);par[q]=fl.includes(q)?2:1;}
  const X=b=>b/mb*W,Y=d=>H-Math.log2(d)/mb*H,px=new Float32Array(N+1).fill(-1),py=new Float32Array(N+1);for(let q=3;q<=Q;q++)if(dep[q]){px[q]=X(Math.log2(q));py[q]=Y(dep[q]);}
  let c=4;for(let i=0;i<=1400;i++){while(c<=N&&!comp[c])c++;if(c>N)break;const b=1.585+(mb-1.585)*i/1400;px[c]=X(b);py[c]=Y(Math.log2(Math.pow(2,b)+1));par[c]=0;c++;}
  hid(W,H,n=>px[n]<0?null:[px[n],py[n]]);out.dw=2;out.tipFull=n=>dep[n]?`<b>${f(n)}</b> (${Math.log2(n).toFixed(2)} bits): its binary pattern repeats after ${f(dep[n])} layers`:"the floor: depth = number of bits";Object.assign(sh,{Q,np,full,fl,fe});}
 else if(name==="fold"){const w=Math.max(2,Math.min(16,P)),M=Math.pow(2,w)-1,cols=new Uint8Array(M);let dark=0,pin=0,pall=0;const fs=[];let m=M;for(let d=3;d*d<=m;d+=2)if(m%d===0){fs.push(d);while(m%d===0)m/=d;}if(m>1)fs.push(m);
  for(let v=0;v<M;v++){cols[v]=fs.some(q=>v%q===0)?1:0;if(cols[v])dark++;}
  for(let n=1;n<=N;n++){par[n]=isP(n)?1:0;if(par[n]){pall++;if(cols[lxFold(n,w)])pin++;}}
  hid(M,Math.ceil(N/M),n=>{const v=lxFold(n,w);return[v,Math.round((n-v)/M)-(v===0&&n>0?1:0)];});out.noexp=false;Object.assign(sh,{w,M,fs,dark,pin,pall});}
 else if(name==="evenodd"){const E=new Uint8Array(N+1),O=new Uint8Array(N+1);let me=0,mo=0;const cnt={},pr={};
  for(let n=1;n<=N;n++){E[n]=lxPop(n&0x55555555);O[n]=lxPop(n&0x2AAAAAAA);me=Math.max(me,E[n]);mo=Math.max(mo,O[n]);const k=E[n]*64+O[n];cnt[k]=(cnt[k]||0)+1;if(isP(n)){pr[k]=(pr[k]||0)+1;par[n]=1;}}
  let mx=0;for(const k in cnt)mx=Math.max(mx,cnt[k]);const sd=Math.ceil(Math.sqrt(mx)),gp=Math.ceil(sd/8)+2,run={};let d0=0,dp=0,o0=0,op=0;
  for(const k in cnt){const e=k>>6,o=k&63;if((e-o)%3===0){d0+=cnt[k];dp+=pr[k]||0;}else{o0+=cnt[k];op+=pr[k]||0;}}
  hid((me+1)*(sd+gp),(mo+1)*(sd+gp),n=>{const k=E[n]*64+O[n],i=run[k]||0;run[k]=i+1;return[E[n]*(sd+gp)+i%sd,(mo-O[n])*(sd+gp)+Math.floor(i/sd)];});out.noexp=false;
  out.tipFull=n=>`<b>${f(n)}</b> = ${n.toString(2)} in binary: ${E[n]} ones in the even layers, ${O[n]} in the odd layers${isP(n)?", prime":""}`;Object.assign(sh,{me,mo,d0,dp,o0,op});}
 else if(name==="xorlayers"){const Kb=Math.floor(Math.log2(N)),L=Math.pow(2,Kb-1),a=new Float64Array(L);let np=0;for(let m=0;m<L;m++){if(isP(2*m+1)){a[m]=1;np++;}}const mu=np/L;for(let m=0;m<L;m++)a[m]-=mu;
  for(let h=1;h<L;h*=2)for(let i=0;i<L;i+=2*h)for(let j=i;j<i+h;j++){const x=a[j],y=a[j+h];a[j]=x+y;a[j+h]=x-y;}
  let mx=0,top=0;for(let m=1;m<L;m++){a[m]/=L*mu;if(Math.abs(a[m])>mx){mx=Math.abs(a[m]);top=m;}}const W=1400,H=800,all=a[L-1],alt=a[Math.floor((L-1)/3)*2+((Kb-1)%2?0:0)],ns=Math.sqrt((1-mu)/mu/L);let big=0;for(let m=1;m<L;m++)if(Math.abs(a[m])>4*ns)big++;
  for(let m=1;m<L&&m+1<=N;m++)par[m+1]=a[m]>0?1:2;hid(W,H,n=>n<2||n>L?null:[(n-1)/L*W,H-Math.abs(a[n-1])/mx*H]);
  const bin=m=>(2*m).toString(2).padStart(Kb,"0");out.label=n=>bin(n-1);out.tipFull=n=>`layers <b>${bin(n-1)}</b> (${lxPop(n-1)} layers; bit 0 left out): primes ${a[n-1]>0?"prefer an even":"prefer an odd"} number of ones there, bias ${a[n-1].toFixed(4)}`;Object.assign(sh,{Kb,L,mu,mx,top:bin(top),all,ns,big,topv:a[top]});}
 else if(name==="raregap"||name==="hardsum"){const rare=name==="raregap",N1=rare?Math.min(10000,N>>4):Math.min(N,60000),pl=[];for(let p=3;p<=N;p+=2)if(isP(p))pl.push(p);const c=new Float64Array(N1+1),v=new Float64Array(N1+1);let mx=0;
  if(rare){const cum=new Int32Array(N+2);for(let n=1;n<=N;n++)cum[n]=cum[n-1]+(n>2&&isP(n)?1:0);for(let n=3;n<=N1;n+=2){let k=0;const lim=N-2*n;for(let i=0;i<pl.length&&pl[i]<=lim;i++)if(!comp[pl[i]+2*n])k++;c[n]=k;v[n]=k/Math.max(1,cum[lim]);}}
  else for(let n=9;n<=N1;n+=2){let k=0;const lim=(n-3)/2;for(let i=0;i<pl.length&&pl[i]<=lim;i++)if(!comp[n-2*pl[i]])k++;c[n]=k;v[n]=k;}
  const n0=rare?3:9,B=512;let hit=0,tot=0,odd=0;for(let s=n0;s<=N1;s+=2*B){const idx=[];for(let n=s;n<s+2*B&&n<=N1;n+=2)idx.push(n);let k=0;for(const n of idx)if(isP(n))k++;idx.sort((x,y)=>v[x]-v[y]);for(let i=0;i<k;i++)if(isP(idx[i]))hit++;tot+=k;odd+=idx.length;}
  for(let n=n0;n<=N1;n+=2){par[n]=isP(n)?1:0;mx=Math.max(mx,rare?v[n]:c[n]);}const W=1400,H=800;
  hid(W,H,n=>n<n0||n>N1||n%2===0?null:[n/N1*W,H-(rare?v[n]:c[n])/mx*H]);out.noexp=false;out.dw=2;
  out.tipFull=n=>rare?`<b>${f(n)}</b>${isP(n)?" (prime)":""}: ${f(c[n])} pairs of primes lie ${f(2*n)} apart`:`<b>${f(n)}</b>${isP(n)?" (prime)":""} = p + 2q in ${f(c[n])} ways`;Object.assign(sh,{N1,hit,tot,odd});}
 else lxM(name,N,P,comp,out,hid,isP);}
'''.replace('@TAB@',tab)
rep('function lxM(name,N,P,comp,out,hid,isP){',helpers.strip('\n')+'\nfunction lxM(name,N,P,comp,out,hid,isP){')
rep(' if(LXM.includes(name)){lxM(name,N,P,comp,out,hid,isP);}',' if(LXM.includes(name)){lxB(name,N,P,comp,out,hid,isP);}')
open('lx.js','w').write(lx)
o=open('opts.txt').read().rstrip('\n')+'\n'
o+='''depthrows|Binary layers: the primes that first show in w layers (Mersenne on the diagonal)
depth|Binary depth of every prime (the floor is Mersenne)
fold|Fold the numbers in P binary layers (P = 13 shows nothing)
evenodd|Ones in the even layers against ones in the odd layers
xorlayers|Every set of bit layers: does its parity favour primes?
raregap|No division: the rarest distances between primes are twice a prime
hardsum|No division: primes are the numbers hardest to write as p + 2q
'''
open('opts.txt','w').write(o)
