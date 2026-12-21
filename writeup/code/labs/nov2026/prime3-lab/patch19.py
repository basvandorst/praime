s=open('prime3.html',encoding='utf-8').read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(a[:70],s.count(a))
    s=s.replace(a,b)
rep('<option value="luc">14. Lucas\'s wheel (proved and fast, when n − 1 comes apart)</option>','<option value="luc">14. Lucas\'s wheel (proved and fast, when n − 1 comes apart)</option>\n      <option value="np">15. Two cells with check turns (proved and fast, when n + 1 comes apart)</option>')
rep('wil:"wil",luc:"luc"}','wil:"wil",luc:"luc",np:"np"}')
rep('"tri","wil","luc"]','"tri","wil","luc","np"]')
rep('||S.v==="wil"||S.v==="luc")','||S.v==="wil"||S.v==="luc"||S.v==="np")',5)
rep('||S.ui==="wil"||S.ui==="luc")','||S.ui==="wil"||S.ui==="luc"||S.ui==="np")',2)
rep('||r==="wil"||r==="luc"','||r==="wil"||r==="luc"||r==="np"')
rep('case"wil":case"luc":return','case"wil":case"luc":case"np":return')
js='''const NPC=new Map();
function duoPow(a,c,e,n){let x=1n%n,y=0n,A=a%n,B=1n%n;while(e>0n){if(e&1n){const t=(x*A+c*y*B)%n;y=(x*B+y*A)%n;x=t;}const t=(A*A+c*B*B)%n;B=2n*A*B%n;A=t;e>>=1n;}return[x,y];}
function bgcd(a,b){while(b){const t=a%b;a=b;b=t;}return a;}
function npTest(n){const Z={r:2,c:0,a:0,cells:[],ok:false,qs:[]};if(n===2n)return{...Z,ok:true,msg:"2 is the only even prime: let through by hand"};if(n%2n===0n)return{...Z,msg:"even: turned away"};
 let c=0;for(const q of DSP){const m=Number(n%BigInt(q));if(m===0){if(n===BigInt(q))continue;return{...Z,msg:"divisible by "+q+": turned away"};}let j=powmod(m,(q-1)/2,q)===1?1:-1;if(q%4===3&&n%4n===3n)j=-j;if(j===-1){c=q;break;}}
 if(!c)return{...Z,msg:"no step up to 199 (a square has none): turned away"};
 let m=n+1n;const qs=[];for(const p of lucPrimes()){if(m===1n)break;const P=BigInt(p);if(P*P>m)break;if(m%P===0n){qs.push(P);while(m%P===0n)m/=P;}}
 if(m>1n){const top=BigInt(LPR[LPR.length-1]);if(m<top*top)qs.push(m);else return{...Z,c,qs,und:true,msg:"n + 1 does not come apart, so this wheel cannot decide"};}
 const C=BigInt(c),e=n+1n;for(let a=1;a<=40;a++){const A=BigInt(a),N=(((A*A-C)%n)+n)%n;if(N===0n)continue;if(bgcd(N,n)!==1n)return{...Z,c,a,qs,msg:"shares a factor with "+(a*a-c)+": turned away"};
  const h=duoPow(A,C,n,n),want=[A%n,n-1n];if(h[0]!==want[0]||h[1]!==want[1])return{r:2,c,a,cells:h,want,ok:false,qs,msg:""};
  let good=true;for(const q of qs){const k=e/q,w=duoPow(A,C,2n*k,n),d0=(((w[0]-bpow(N,k,n))%n)+n)%n,nm=(((d0*d0-C*w[1]*w[1])%n)+n)%n;if(bgcd(nm,n)!==1n){good=false;break;}}
  if(good)return{r:2,c,a,cells:h,want,ok:true,qs,msg:""};}
 return{...Z,c,qs,und:true,msg:"no start up to 40 makes a round trip of exactly n + 1 turns: not decided"};}
'''
rep('const WIL=new Map();',js+'const WIL=new Map();')
rep('function oneOk(k){if(S.v==="luc"){','function oneOk(k){if(S.v==="np"){let v=NPC.get(k);if(v===undefined){v=npTest(BigInt(k));NPC.set(k,v);}return v;}if(S.v==="luc"){')
rep(' if(S.ui==="luc"){out.textContent="Turning…";',''' if(S.ui==="np"){out.textContent="Turning…";setTimeout(()=>{const t0=performance.now(),Q=npTest(n),tm=Math.max(1,Math.round(performance.now()-t0)).toLocaleString("en-US")+" ms",qt=Q.qs.map(q=>q.toString().length>12?"a prime of "+q.toString().length+" digits":q.toLocaleString("en-US")).join(", ");
   if(Q.und)out.textContent=name+": "+Q.msg+" ("+tm+"). Machine 11 can still test it.";else if(!Q.cells.length)out.innerHTML=Q.ok?`<span style="color:var(--green);font-weight:600">${name}: ${Q.msg}.</span>`:name+": "+Q.msg+". Not prime.";
   else if(Q.ok)out.innerHTML=`<span style="color:var(--green);font-weight:600">${name}: with step ${Q.c} and start ${Q.a} the two cells are home after n turns, and at none of the check turns (n + 1)/q, q = ${qt}, is the round trip finished (${tm}). Prime, and that is proved (Lucas and Lehmer).</span>`;
   else out.textContent=`${name}: with step ${Q.c} the two cells are not home after n turns (${tm}). Certainly not prime.`;},30);return;}
 if(S.ui==="luc"){out.textContent="Turning…";''')
rep('let cur=new Int32Array(r),A=null;cur[0]=1%T;if(Q3){','let cur=new Int32Array(r),A=null;cur[0]=1%T;if(Q3&&S.v==="tri"){')
rep('else if(S.v==="luc"){nx[0]=t<T?cur[0]*c%T:cur[0];}','else if(S.v==="luc"){nx[0]=t<T?cur[0]*c%T:cur[0];}else if(S.v==="np"){nx[0]=(Q3.a*cur[0]+c*cur[1])%T;nx[1]=(cur[0]+Q3.a*cur[1])%T;}')
rep('function pasTri(T,r,c,Q3){const key=T+"|"+r+"|"+c+"|"+(Q3?Q3.w:0)+S.v;','function pasTri(T,r,c,Q3){const key=T+"|"+r+"|"+c+"|"+(Q3?Q3.w+"|"+Q3.a:0)+S.v;')
rep('tri=S.v==="tri"||S.v==="wil"||S.v==="luc",P=pasTri(T,Q.r,duo?Q.c:S.v==="luc"?Q.a:0,S.v==="tri"?Q:null),','tri=S.v==="tri"||S.v==="wil"||S.v==="luc"||S.v==="np",P=pasTri(T,Q.r,duo||S.v==="np"?Q.c:S.v==="luc"?Q.a:0,S.v==="tri"||S.v==="np"?Q:null),')
rep('luc=S.v==="luc",tri=S.v==="tri"||wil||luc,','luc=S.v==="luc",np=S.v==="np",tri=S.v==="tri"||wil||luc||np,')
rep('label(luc?"wheel "+f(T)+(Q.a?" · one cell, multiplied by "+Q.a+" every turn":""):','label(np?"wheel "+f(T)+(Q.c?" · two cells, step "+Q.c+(Q.a?", start "+Q.a:""):""):luc?"wheel "+f(T)+(Q.a?" · one cell, multiplied by "+Q.a+" every turn":""):')
rep('label((duo&&i===1&&good)||(wil&&good&&T>2)?"−1":','label(((duo||np)&&i===1&&good)||(wil&&good&&T>2)?"−1":')
rep('   if(r==="luc")v=!Q.cells.length?','''   if(r==="np")v=!Q.cells.length?` Wheel ${f(T)}: ${Q.msg}.`:Q.ok?` Wheel ${f(T)} has two cells with step ${Q.c}; they start at ${Q.a} and 1. After ${f(T)} turns they read ${f(Number(Q.cells[0]))} and −1, and at the check turns ${Q.qs.map(q=>f((T+1)/Number(q))).join(", ")} the round trip is not finished. <span class="g">So the round trip takes exactly ${f(T+1)} turns: ${f(T)} is prime, and this is a proof.</span>`:` Wheel ${f(T)} has two cells with step ${Q.c}; they start at ${Q.a} and 1. After ${f(T)} turns they read ${f(Number(Q.cells[0]))} and ${f(Number(Q.cells[1]))}, not ${Q.a} and −1: ${f(T)} is not prime.`;
   else if(r==="luc")v=!Q.cells.length?''')
rep(' luc:"Proved and fast, with a catch.',' np:"The partner of machine 14, and the idea behind the test that found the largest known primes. It is the two-cell wheel of machine 11 with check turns. The cells start at a and 1 (a = 1, 2, 3 and so on, until one works); one turn makes the first cell a times itself plus c times the second, and the second cell the first plus a times the second. Machine 11 only asks whether the cells read a and −1 after n turns. This machine also looks at the check turns (n + 1)/q, where q runs through the primes that divide n + 1: there the round trip of the wheel must not be finished yet. Then the round trip takes exactly n + 1 turns, and only a prime allows a trip that long. This is a proof (Lucas and Lehmer). The catch is the one of machine 14, with n + 1 in place of n − 1. For a Mersenne number 2^p − 1 there is no catch: n + 1 = 2^p comes apart at once, the step is 3, and the wheel is the Lucas–Lehmer test. Under Machine you can prove 2^521-1 or 2^4423-1 yourself; for 2^16+1 this wheel has to give up and machine 14 takes over.",\n luc:"Proved and fast, with a catch.')
rep('and machine 14 is proved and fast when n − 1 can be taken apart:','and machines 14 and 15 are proved and fast when n − 1 or n + 1 can be taken apart:')
open('prime3.html','w',encoding='utf-8').write(s); print('patched',len(s))
