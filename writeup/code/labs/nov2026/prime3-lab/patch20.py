s=open('prime3.html',encoding='utf-8').read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(a[:70],s.count(a))
    s=s.replace(a,b)
rep('<option value="np">15. Two cells with check turns (proved and fast, when n + 1 comes apart)</option>','<option value="np">15. Two cells with check turns (proved and fast, when n + 1 comes apart)</option>\n      <option value="ec">16. Curve wheel (proved for every number: choose the wheel size)</option>')
rep('luc:"luc",np:"np"}','luc:"luc",np:"np",ec:"ec"}')
rep('"wil","luc","np"]','"wil","luc","np","ec"]')
rep('||S.v==="luc"||S.v==="np")','||S.v==="luc"||S.v==="np"||S.v==="ec")',5)
rep('||S.ui==="luc"||S.ui==="np")','||S.ui==="luc"||S.ui==="np"||S.ui==="ec")',2)
rep('||r==="luc"||r==="np"','||r==="luc"||r==="np"||r==="ec"')
rep('case"luc":case"np":return','case"luc":case"np":case"ec":return')
js='''const ECC=new Map();
function ecInv(v,n){v=((v%n)+n)%n;let a=v,b=n,x0=1,x1=0;while(b){const q=Math.floor(a/b),t=a-q*b;a=b;b=t;const u=x0-q*x1;x0=x1;x1=u;}return[a,((x0%n)+n)%n];}
function ecAdd(P,Q,a,n){if(P===null)return Q;if(Q===null)return P;let num,den;
 if(P[0]===Q[0]){if((P[1]+Q[1])%n===0)return null;if(P[1]!==Q[1])return{f:gcd(Math.abs(P[1]-Q[1]),n)};num=(3*(P[0]*P[0]%n)+a)%n;den=2*P[1]%n;}else{num=(Q[1]-P[1]+n)%n;den=(Q[0]-P[0]+n)%n;}
 const iv=ecInv(den,n);if(iv[0]!==1)return{f:iv[0]};const l=num*iv[1]%n,x=((l*l-P[0]-Q[0])%n+2*n)%n;return[x,((l*((P[0]-x+n)%n)-P[1])%n+n)%n];}
function ecMul(k,P,a,n){let R=null,B=P;while(k>0){if(k%2===1){R=ecAdd(R,B,a,n);if(R&&R.f)return R;}k=Math.floor(k/2);if(k>0){B=ecAdd(B,B,a,n);if(B===null)return R;if(B.f)return B;}}return R;}
function ecTest(N){const Z={r:1,c:0,cells:[],ok:false,m:0,q:0,a:0,x0:0};if(N===2n||N===3n)return{...Z,ok:true,msg:N+" is let through by hand"};
 if(N%2n===0n)return{...Z,msg:"even: turned away"};if(N%3n===0n)return{...Z,msg:"divisible by 3: turned away"};if(N>3000000n)return{...Z,big:true,msg:"too many positions to count one by one"};
 const n=Number(N),cnt=new Int32Array(n);for(let y=0;y<n;y++)cnt[y*y%n]++;const bound=Math.pow(Math.pow(n,0.25)+1,2),cs=[];
 for(let a=1;a<=12;a++)cs.push([a,(a+1)%n]);if(n<60)for(let a=0;a<n;a++)for(let x=0;x<n;x++)cs.push([a,x]);
 for(const[a,x0]of cs){const b=((1-(x0*x0%n)*x0%n-a*x0%n)%n+2*n)%n,P=[x0,1%n],g=gcd(((4*a*a*a+27*(b*b%n))%n),n);if(g===n)continue;
  const bad=m=>({r:1,c:0,cells:[BigInt(m)],want:[-1n],ok:false,m,q:0,a,b,x0,msg:""});if(g>1)return bad(0);
  let m=1;for(let x=0;x<n;x++)m+=cnt[((x*x%n)*x%n+a*x+b)%n];
  const R=ecMul(m,P,a,n);if(R!==null)return bad(m);
  let q=1,t=m;for(let d=2;d*d<=t;d++)while(t%d===0){q=d;t/=d;}if(t>1)q=Math.max(q,t);if(q<=bound)continue;
  const Sp=ecMul(m/q,P,a,n);if(Sp===null)continue;if(Sp.f)return bad(m);
  return{r:1,c:0,cells:[BigInt(m)],want:[BigInt(m)],ok:true,m,q,a,b,x0,msg:""};}
 return{...Z,und:true,msg:"no curve gave a proof: not decided"};}
'''
rep('const WIL=new Map();',js+'const WIL=new Map();')
rep('function oneOk(k){if(S.v==="np"){','function oneOk(k){if(S.v==="ec"){let v=ECC.get(k);if(v===undefined){v=ecTest(BigInt(k));ECC.set(k,v);}return v;}if(S.v==="np"){')
rep(' if(S.ui==="np"){out.textContent="Turning…";',''' if(S.ui==="ec"){if(n>3000000n){out.textContent=name+": this page counts the positions of a curve wheel one by one, and that would be about as many as the number itself. Programs that find the count in a cleverer way have proved a number of 109,297 digits with this idea.";return;}out.textContent="Turning…";setTimeout(()=>{const t0=performance.now(),Q=ecTest(n),tm=Math.max(1,Math.round(performance.now()-t0)).toLocaleString("en-US")+" ms",L=x=>x.toLocaleString("en-US");
   if(Q.und)out.textContent=name+": "+Q.msg+" ("+tm+").";else if(!Q.cells.length)out.innerHTML=Q.ok?`<span style="color:var(--green);font-weight:600">${name}: ${Q.msg}.</span>`:name+": "+Q.msg+". Not prime.";
   else if(Q.ok)out.innerHTML=`<span style="color:var(--green);font-weight:600">${name}: the curve y² = x³ + ${Q.a}x + ${L(Q.b)} is a wheel with ${L(Q.m)} positions. It is home after ${L(Q.m)} turns and not after ${L(Q.m/Q.q)} turns (${L(Q.m)} = ${L(Q.m/Q.q)} × ${L(Q.q)}) (${tm}). Prime, and that is proved (Goldwasser and Kilian).</span>`;
   else out.textContent=Q.m?`${name}: the curve y² = x³ + ${Q.a}x + ${L(Q.b)} would be a wheel with ${L(Q.m)} positions if the number were prime, but it is not home after ${L(Q.m)} turns (${tm}). Certainly not prime.`:`${name} shares a factor with a curve (${tm}). Certainly not prime.`;},30);return;}
 if(S.ui==="np"){out.textContent="Turning…";''')
rep('function pasTri(T,r,c,Q3){const key=T+"|"+r+"|"+c+"|"+(Q3?Q3.w+"|"+Q3.a:0)+S.v;if(PTR.key===key)return PTR;PTR.key=key;','function pasTri(T,r,c,Q3){const key=T+"|"+r+"|"+c+"|"+(Q3?Q3.w+"|"+Q3.a:0)+S.v;if(PTR.key===key)return PTR;PTR.key=key;if(S.v==="ec"){const M=Q3.m,nr=Math.min(M,96),rows=[],P0=[Q3.x0,1%T];let pt=null,dead=false;for(let t=1;t<=M&&!dead;t++){pt=ecAdd(pt,P0,Q3.a,T);if(pt&&pt.f){dead=true;break;}if(rows.length<nr&&t-1===Math.floor(rows.length*M/nr)){const w=new Int32Array(2);if(pt){w[0]=pt[0];w[1]=pt[1];}rows.push(w);}}PTR.rows=rows;PTR.last=new Int32Array(2);return PTR;}')
rep('tri=S.v==="tri"||S.v==="wil"||S.v==="luc"||S.v==="np",P=pasTri(T,Q.r,duo||S.v==="np"?Q.c:S.v==="luc"?Q.a:0,S.v==="tri"||S.v==="np"?Q:null),y0=100,H=92,bw=(W-12)/Q.r,rh=H/P.rows.length;label("all "+f(T)+" turns, top to bottom; the bottom row is the last turn",','ec=S.v==="ec",tri=S.v==="tri"||S.v==="wil"||S.v==="luc"||S.v==="np",nb=ec?2:Q.r,P=pasTri(T,Q.r,duo||S.v==="np"?Q.c:S.v==="luc"?Q.a:0,S.v==="tri"||S.v==="np"||ec?Q:null),y0=100,H=92,bw=(W-12)/nb,rh=H/Math.max(1,P.rows.length);label(ec?"all "+f(Q.m)+" turns of the curve wheel, top to bottom: the two numbers of the point; home is the point at infinity":"all "+f(T)+" turns, top to bottom; the bottom row is the last turn",')
rep('for(let i=0;i<P.rows.length;i++){const row=P.rows[i],y=y0+i*rh;for(let k=0;k<Q.r;k++){','for(let i=0;i<P.rows.length;i++){const row=P.rows[i],y=y0+i*rh;for(let k=0;k<nb;k++){')
rep(' for(let k=0;k<Q.r;k++){const v=P.last[k],must=duo||k===0||k===Q.j;ctx.fillStyle=(tri?',' for(let k=0;k<nb;k++){const v=P.last[k],must=duo||k===0||k===Q.j;ctx.fillStyle=ec?(Q.ok?C.home:"#c2566b"):(tri?')
rep('must&&v===1)?C.home:v===0?"#16243a":"#c2566b";ctx.fillRect(6+k*bw,y0+H+4,bw-1,10);}}','must&&v===1)?C.home:v===0?"#16243a":"#c2566b");ctx.fillRect(6+k*bw,y0+H+4,bw-1,10);}}')
rep('luc=S.v==="luc",np=S.v==="np",tri=S.v==="tri"||wil||luc||np,','luc=S.v==="luc",np=S.v==="np",ec=S.v==="ec",tri=S.v==="tri"||wil||luc||np||ec,')
rep('label(np?"wheel "+f(T)+(Q.c?" · two cells, step "+Q.c+(Q.a?", start "+Q.a:""):""):','label(ec?"wheel "+f(T)+(Q.m?" · curve y² = x³ + "+Q.a+"x + "+f(Q.b)+" · positions:":""):np?"wheel "+f(T)+(Q.c?" · two cells, step "+Q.c+(Q.a?", start "+Q.a:""):""):')
rep('   if(r==="np")v=!Q.cells.length?','''   if(r==="ec")v=!Q.cells.length?` Wheel ${f(T)}: ${Q.msg}.`:Q.ok?` Wheel ${f(T)}: the points of the curve y² = x³ + ${Q.a}x + ${f(Q.b)} form a wheel with ${f(Q.m)} positions. It is home after ${f(Q.m)} turns and not after ${f(Q.m/Q.q)} turns, and ${f(Q.q)} is prime. <span class="g">A wheel that large cannot hide inside a factor of ${f(T)}: ${f(T)} is prime, and this is a proof.</span>`:Q.m?` Wheel ${f(T)}: if ${f(T)} were prime, the curve y² = x³ + ${Q.a}x + ${f(Q.b)} would be a wheel with ${f(Q.m)} positions. After ${f(Q.m)} turns it is not home: ${f(T)} is not prime.`:` Wheel ${f(T)} shares a factor with its curve: ${f(T)} is not prime.`;
   else if(r==="np")v=!Q.cells.length?''')
rep(' np:"The partner of machine 14,',' ec:"The wheel whose size you can choose. On machines 14 and 15 the wheel of n has n − 1 or n + 1 positions, take it or leave it, and you are stuck when that number does not come apart. A curve gives more wheels. Take the pairs (x, y) with y² = x³ + ax + b, counted with remainders after division by n. There is a rule to add two such points, and adding the start point again and again goes round a wheel and comes home (home is an extra point, called the point at infinity). The number of positions m is close to n, but it changes with a and b. So the machine tries curves until m has a large prime factor q. Then it checks that the wheel is home after m turns and not after m/q turns. A wheel that large cannot live inside a factor of n, so n is prime. This is a proof (Goldwasser and Kilian, 1986), and it works for every number. This page counts the positions one by one, which is slow, so the box under Machine stops at 3,000,000. Programs that find m in a cleverer way (Atkin and Morain) have proved a number of 109,297 digits. It is the method that is proved and practical for every number; but it is a search for the right wheel and a chain of proofs, not one small wheel.",\n np:"The partner of machine 14,')
rep('and machines 14 and 15 are proved and fast when n − 1 or n + 1 can be taken apart:','machines 14 and 15 are proved and fast when n − 1 or n + 1 can be taken apart, and machine 16 chooses a wheel whose size can be taken apart:')
open('prime3.html','w',encoding='utf-8').write(s); print('patched',len(s))
