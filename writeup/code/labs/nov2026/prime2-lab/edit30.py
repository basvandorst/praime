lx=open('lx.js').read()
names=["nocarry","carrylink","twoworlds","rotate","runs","bases"]
def rep(a,b,c=1):
    global lx
    assert lx.count(a)==c,(a[:70],lx.count(a)); lx=lx.replace(a,b)
rep('const LXN=["depthrows",','const LXN=['+",".join('"%s"'%n for n in names)+',"depthrows",')
rep('LXP=["fold",','LXP=["nocarry","carrylink","fold",')
rep('const LXSC={"depthrows":0,','const LXSC={'+",".join('"%s":0'%n for n in names)+',"depthrows":0,')
rep('const LXM=["depthrows",','const LXM=['+",".join('"%s"'%n for n in names)+',"depthrows",')
helpers=r'''
function lxPmod(a,f){const df=31-Math.clz32(f);for(let b=31-Math.clz32(a);b>=df&&a;b=31-Math.clz32(a)){a^=f<<(b-df);}return a;}
function lxBigMR(n){if(n<2n)return false;for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n]){if(n===p)return true;if(n%p===0n)return false;}let d=n-1n,s=0;while(d%2n===0n){d/=2n;s++;}
 const pw=(b,e)=>{let r=1n;b%=n;while(e>0n){if(e&1n)r=r*b%n;b=b*b%n;e>>=1n;}return r;};
 for(const a of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n]){let x=pw(a,d);if(x===1n||x===n-1n)continue;let ok=false;for(let i=1;i<s;i++){x=x*x%n;if(x===n-1n){ok=true;break;}}if(!ok)return false;}return true;}
function lxC(name,N,P,comp,out,hid,isP){const sh=out.sh={kind:name},par=out.parity=new Uint8Array(N+1),f=x=>x.toLocaleString("en-US");out.noexp=true;out.dw=1;
 if(name==="nocarry"){const okp=q=>q>=3&&q<=61&&isP(q),p=okp(P)?P:31;let d=1,x=2;while(x!==1){x=x*2%p;d++;}const R=(1n<<BigInt(p))-1n,bl=v=>v.toString(2).length,fs=[];
  const pdiv=(a,m)=>{let q=0n;const dm=bl(m);while(a>0n&&bl(a)>=dm){const s=BigInt(bl(a)-dm);q|=1n<<s;a^=m<<s;}return[q,a];};
  if(d<p-1&&d<=14){let rem=R;for(let c=(1<<d)+1;c<(1<<(d+1))&&rem>1n;c+=2){const r=pdiv(rem,BigInt(c));if(r[1]===0n){fs.push(BigInt(c));rem=r[0];}}}
  const rows=[],row=(v,off,k,t)=>rows.push({v,off,k,t});
  if(fs.length){let acc=fs[0];row(acc,0,1,`pattern ${fs[0]}`);for(let i=1;i<fs.length;i++){const m=fs[i];rows.push(null);row(m,0,1,`times pattern ${m}, without carries`);rows.push(null);let nx=0n;for(let b=0;b<bl(m);b++)if((m>>BigInt(b))&1n){row(acc<<BigInt(b),0,1,`copy shifted by ${b}`);nx^=acc<<BigInt(b);}rows.push(null);acc=nx;row(acc,0,i===fs.length-1?2:1,i===fs.length-1?`the strip of ${p} ones`:`product so far: ${acc}`);}}
  else row(R,0,2,`the strip of ${p} ones: it cannot be split without carries`);
  const qs=LXDT.split(";")[p-1].split(",").map(s=>BigInt(s)),off=p+8,nl=rows.length;let cr=0;
  if(qs.length>1){const a=qs[0],b=R/a;let r0=0;const col=new Int32Array(2*p+2);row(a,off,1,`with carries: the prime ${a}`);rows[rows.length-1].y=r0++;rows.push({v:b,off,k:1,t:`times ${b}`,y:r0++});r0++;for(let i=0;i<bl(a);i++)if((a>>BigInt(i))&1n){rows.push({v:b<<BigInt(i),off,k:1,t:`copy shifted by ${i}`,y:r0++});for(let j=0;j<bl(b);j++)if((b>>BigInt(j))&1n)col[i+j]++;}r0++;rows.push({v:R,off,k:2,t:`the columns add up, with carries, to the strip of ${p} ones`,y:r0++});for(let j=0;j<2*p;j++)if(col[j]>1)cr++;}
  else rows.push({v:R,off,k:2,t:`with carries: 2^${p} − 1 is prime, no stack exists`,y:0});
  const px=new Float32Array(N+1).fill(-1),py=new Float32Array(N+1),tp=new Array(N+1);let c=1,y=0,mh=0;const ex=new Set(MEXP),sc=4;
  for(const r of rows){if(!r){y++;continue;}const yy=r.y!==undefined?r.y:y++;mh=Math.max(mh,yy);const L=bl(r.v);for(let j=0;j<L&&c<=N;j++){const on=(r.v>>BigInt(j))&1n;while(ex.has(c))c++;if(c>N)break;px[c]=(r.off+p-1-j+ (r.off?0:0))*sc;py[c]=yy*sc;par[c]=on?r.k:0;tp[c]=r.t;c++;}}
  hid((2*p+10)*sc,(mh+2)*sc,n=>px[n]<0||px[n]>=(2*p+10)*sc?null:[Math.max(0,px[n]),py[n]]);out.dw=3;out.label=()=>"";out.tipFull=n=>tp[n]||"";Object.assign(sh,{p,d,fs:fs.map(String),qs:qs.map(String),cr});}
 else if(name==="carrylink"){const w=Math.max(3,Math.min(9,P>9?7:P)),M=Math.pow(2,w)-1;let a0=0,g0=0,a1=0,g1=0;
  for(let n=1;n<=N;n++){const g=lxPmod(n,M)===0,z=n%M===0;par[n]=g?2:0;if(z){a0++;if(g)g0++;}else{a1++;if(g)g1++;}}
  hid(M,Math.ceil(N/M)+1,n=>[n%M,Math.floor(n/M)]);Object.assign(sh,{w,M,a0,g0,a1,g1});}
 else if(name==="twoworlds"){const irr=new Uint8Array(N+1).fill(1);irr[0]=0;irr[1]=0;const top=31-Math.clz32(N);
  for(let fq=2;fq<(1<<(Math.floor(top/2)+1));fq++){if(!irr[fq])continue;const df=31-Math.clz32(fq);for(let g=2;g<(1<<(top+1-df));g++){let r=0;for(let i=0;i<=df;i++)if((fq>>i)&1)r^=g<<i;if(r<=N)irr[r]=0;}}
  let np=0,ni=0,nb=0;for(let n=2;n<=N;n++){const a=isP(n);if(a)np++;if(irr[n])ni++;if(a&&irr[n])nb++;par[n]=a?(irr[n]?2:1):0;}
  const sd=Math.ceil(Math.sqrt(N));hid(sd,sd,n=>[(n-1)%sd,Math.floor((n-1)/sd)]);out.noexp=false;out.tipFull=n=>`<b>${f(n)}</b> = ${n.toString(2)}: ${isP(n)?"prime":"not prime"} with carries, ${irr[n]?"cannot be split":"splits"} without carries`;Object.assign(sh,{np,ni,nb});}
 else if(name==="rotate"){const Kb=Math.floor(Math.log2(N)),L=Math.pow(2,Kb),W=1400,H=800,shr=new Float32Array(N+1);let np=0,sum=0;const full=[];let best=[0,0,0,0];
  for(let q=3;q<L;q+=2){if(!isP(q))continue;const w=32-Math.clz32(q),m=Math.pow(2,w)-1;let k=0;for(let r=0;r<w;r++){const x=((q<<r)|(q>>>(w-r)))&m;if(isP(x))k++;}shr[q]=k/w;np++;sum+=k/w;par[q]=k===w?2:1;if(k===w)full.push(q);else if(w>=10&&k/w>best[0])best=[k/w,q,k,w];}
  hid(W,H,n=>shr[n]>0?[Math.log2(n)/Kb*W,H-shr[n]*H*0.97+((n*7919)%7)]:null);out.dw=2;out.tipFull=n=>`<b>${f(n)}</b> = ${n.toString(2)}: ${Math.round(shr[n]*(32-Math.clz32(n)))} of its ${32-Math.clz32(n)} rotations are prime`;Object.assign(sh,{Kb,np,mean:sum/np,full,best});}
 else if(name==="runs"){const W=1400,bh=70,cnt={},rn=new Uint8Array(N+1);let mr=0;const one=[];
  for(let q=3;q<=N;q+=2){if(!isP(q))continue;let r=1;const t=q^(q>>1);r=lxPop(t&(Math.pow(2,31-Math.clz32(q))-1))+1;rn[q]=r;cnt[r]=(cnt[r]||0)+1;mr=Math.max(mr,r);par[q]=r===1?2:1;if(r===1)one.push(q);}
  hid(W,((mr+1)/2)*(bh+12),n=>rn[n]?[Math.log2(n)/Math.log2(N)*W,((rn[n]-1)/2)*(bh+12)+(rn[n]===1?bh/2:(n*7919)%bh)]:null);out.dw=2;out.tipFull=n=>`<b>${f(n)}</b> = ${n.toString(2)}: ${rn[n]} run${rn[n]===1?"":"s"} of equal bits`;Object.assign(sh,{cnt,mr,one});}
 else if(name==="bases"){const BM=N>=100000?160:N>=20000?100:60,W=1400,sc=5,lim=1n<<60n,px=new Float32Array(N+1).fill(-1),py=new Float32Array(N+1),tp=new Array(N+1),seen={},ex=new Set(MEXP);let c=1,np=0;const dup=[];
  const put=(x,y,k,t)=>{while(ex.has(c))c++;if(c>N)return;px[c]=x;py[c]=y;par[c]=k;tp[c]=t;c++;};const pts=[];
  for(let b=2;b<=BM;b++){let v=BigInt(1+b+b*b),w=3;const B=BigInt(b);while(v<lim){if(lxBigMR(v)){const s=v.toString();pts.push([b,w,s,Math.log2(Number(v))]);if(seen[s]){dup.push(s);}else seen[s]=b;np++;}v=v*B+1n;w++;}}
  for(const [b,w,s,l] of pts)put(l/60*W,(b-2)*sc,dup.includes(s)?2:1,`<b>${s}</b> is ${w} ones in base ${b}`);
  for(const s of dup){const l=Math.log2(Number(s));for(let y=0;y<(BM-1)*sc;y+=3)put(l/60*W+1,y,0,"");}
  hid(W,(BM-1)*sc+4,n=>px[n]<0?null:[px[n],py[n]]);out.dw=3;out.label=()=>"";out.tipFull=n=>tp[n]||"";Object.assign(sh,{BM,np,dup});}
 else lxB(name,N,P,comp,out,hid,isP);}
'''
rep('function lxB(name,N,P,comp,out,hid,isP){',helpers.strip('\n')+'\nfunction lxB(name,N,P,comp,out,hid,isP){')
rep(' if(LXM.includes(name)){lxB(name,N,P,comp,out,hid,isP);}',' if(LXM.includes(name)){lxC(name,N,P,comp,out,hid,isP);}')
open('lx.js','w').write(lx)
o=open('opts.txt').read().rstrip('\n')+'\n'
o+='''nocarry|Without carries: 2^P − 1 splits into patterns (try P = 7, 17, 31, 11)
carrylink|With and without carries agree: multiples of 2^P − 1 (P = 3 to 9)
twoworlds|Prime with carries, prime without carries, or both
rotate|Rotate the binary layers: how many rotations of a prime are prime
runs|Primes by the number of runs of equal bits (one run = Mersenne)
bases|All ones in base b: 31 and 8,191 are all ones twice
'''
open('opts.txt','w').write(o)
