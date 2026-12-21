s=open('prime3.html',encoding='utf-8').read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(a[:70],s.count(a))
    s=s.replace(a,b)
rep('<option value="wil">13. Wilson\'s wheel (proved, but every turn is needed)</option>','<option value="wil">13. Wilson\'s wheel (proved, but every turn is needed)</option>\n      <option value="luc">14. Lucas\'s wheel (proved and fast, when n − 1 comes apart)</option>')
rep('tri:"tri",wil:"wil"}','tri:"tri",wil:"wil",luc:"luc"}')
rep('"pascal","duo","tri","wil"]','"pascal","duo","tri","wil","luc"]')
rep('(S.v==="pascal"||S.v==="duo"||S.v==="tri"||S.v==="wil")','(S.v==="pascal"||S.v==="duo"||S.v==="tri"||S.v==="wil"||S.v==="luc")',5)
rep('(S.ui==="pascal"||S.ui==="duo"||S.ui==="tri"||S.ui==="wil")','(S.ui==="pascal"||S.ui==="duo"||S.ui==="tri"||S.ui==="wil"||S.ui==="luc")',2)
rep('r==="pascal"||r==="duo"||r==="tri"||r==="wil"','r==="pascal"||r==="duo"||r==="tri"||r==="wil"||r==="luc"')
rep('case"pascal":case"duo":case"tri":case"wil":return','case"pascal":case"duo":case"tri":case"wil":case"luc":return')
js='''const LUC=new Map();let LPR=null;
function lucPrimes(){if(LPR)return LPR;const N=1000000,sv=new Uint8Array(N+1);LPR=[];for(let i=2;i<=N;i++){if(!sv[i]){LPR.push(i);for(let j=i*i;j<=N;j+=i)sv[j]=1;}}return LPR;}
function bpow(a,e,n){let r=1n%n;a%=n;while(e>0n){if(e&1n)r=r*a%n;a=a*a%n;e>>=1n;}return r;}
function lucTest(n){if(n===2n)return{r:1,c:0,cells:[],ok:true,a:0,qs:[],msg:"2 is the only even prime: let through by hand"};if(n%2n===0n)return{r:1,c:0,cells:[],ok:false,a:0,qs:[],msg:"even: turned away"};
 let m=n-1n;const qs=[];for(const p of lucPrimes()){if(m===1n)break;const P=BigInt(p);if(P*P>m)break;if(m%P===0n){qs.push(P);while(m%P===0n)m/=P;}}
 if(m>1n){const top=BigInt(LPR[LPR.length-1]);if(m<top*top)qs.push(m);else return{r:1,c:0,cells:[],ok:false,und:true,a:0,qs,msg:"n − 1 does not come apart, so this wheel cannot decide"};}
 const e=n-1n;for(let a=2;a<=250;a++){const A=BigInt(a);if(A>=n)break;const v=bpow(A,e,n);if(v!==1n)return{r:1,c:0,cells:[v],want:[1n],ok:false,a,qs,msg:""};
  let good=true;for(const q of qs)if(bpow(A,e/q,n)===1n){good=false;break;}
  if(good)return{r:1,c:0,cells:[1n],want:[1n],ok:true,a,qs,msg:""};}
 return{r:1,c:0,cells:[],ok:false,und:true,a:0,qs,msg:"no step up to 250 gives a first return at turn n − 1: not decided"};}
'''
rep('const WIL=new Map();',js+'const WIL=new Map();')
rep('function oneOk(k){if(S.v==="wil"){','function oneOk(k){if(S.v==="luc"){let v=LUC.get(k);if(v===undefined){v=lucTest(BigInt(k));LUC.set(k,v);}return v;}if(S.v==="wil"){')
rep('function pasParse(t){t=t.replace(/[\\s,_]/g,"").replace(/−/g,"-");const m=/^(\\d{1,6})\\^(\\d{1,5})([+-]\\d{1,18})?$/.exec(t);if(m){if(Number(m[2])*Math.log10(Math.max(2,Number(m[1])))>2000)return null;return BigInt(m[1])**BigInt(m[2])+BigInt(m[3]||0);}',
    'function pasParse(t){t=t.replace(/[\\s,_]/g,"").replace(/−/g,"-").replace(/[×x]/g,"*");const m=/^(?:(\\d{1,9})\\*)?(\\d{1,6})\\^(\\d{1,5})([+-]\\d{1,18})?$/.exec(t);if(m){if(Number(m[3])*Math.log10(Math.max(2,Number(m[2])))>1990)return null;return BigInt(m[1]||1)*BigInt(m[2])**BigInt(m[3])+BigInt(m[4]||0);}')
rep(' if(S.ui==="wil"){if(n>50000000n){',''' if(S.ui==="luc"){out.textContent="Turning…";setTimeout(()=>{const t0=performance.now(),Q=lucTest(n),tm=Math.max(1,Math.round(performance.now()-t0)).toLocaleString("en-US")+" ms",qt=Q.qs.map(q=>q.toString().length>12?"a prime of "+q.toString().length+" digits":q.toLocaleString("en-US")).join(", ");
   if(Q.und)out.textContent=name+": "+Q.msg+" ("+tm+"). Machine 11 can still test it.";else if(!Q.cells.length)out.textContent=name+": "+Q.msg+".";
   else if(Q.ok)out.innerHTML=`<span style="color:var(--green);font-weight:600">${name}: with step ${Q.a} the wheel is home after n − 1 turns and at none of the check turns (n − 1)/q, q = ${qt} (${tm}). Prime, and that is proved (Lucas, 1876).</span>`;
   else out.textContent=`${name}: with step ${Q.a} the wheel is not home after n − 1 turns (${tm}). Certainly not prime.`;},30);return;}
 if(S.ui==="wil"){if(n>50000000n){''')
rep('if(S.v==="wil"){nx[0]=t<T?cur[0]*t%T:cur[0];}','if(S.v==="wil"){nx[0]=t<T?cur[0]*t%T:cur[0];}else if(S.v==="luc"){nx[0]=t<T?cur[0]*c%T:cur[0];}')
rep('duo=S.v==="duo",tri=S.v==="tri"||S.v==="wil",P=pasTri(T,Q.r,duo?Q.c:0,S.v==="tri"?Q:null),','duo=S.v==="duo",tri=S.v==="tri"||S.v==="wil"||S.v==="luc",P=pasTri(T,Q.r,duo?Q.c:S.v==="luc"?Q.a:0,S.v==="tri"?Q:null),')
rep('duo=S.v==="duo",wil=S.v==="wil",tri=S.v==="tri"||wil,','duo=S.v==="duo",wil=S.v==="wil",luc=S.v==="luc",tri=S.v==="tri"||wil||luc,')
rep('label(wil?"wheel "+f(T)+" · one cell, multiplied by 1, 2, 3, …":','label(luc?"wheel "+f(T)+(Q.a?" · one cell, multiplied by "+Q.a+" every turn":""):wil?"wheel "+f(T)+" · one cell, multiplied by 1, 2, 3, …":')
rep('   if(r==="wil")v=` Wheel ${f(T)} has one cell.','''   if(r==="luc")v=!Q.cells.length?` Wheel ${f(T)}: ${Q.msg}.`:Q.ok?` Wheel ${f(T)} has one cell, multiplied by ${Q.a} at every turn. After ${f(T-1)} turns it reads 1, and at the check turns ${Q.qs.map(q=>f((T-1)/Number(q))).join(", ")} it does not. <span class="g">So turn ${f(T-1)} is the first time the wheel is home: ${f(T)} is prime, and this is a proof.</span>`:` Wheel ${f(T)} has one cell, multiplied by ${Q.a} at every turn. After ${f(T-1)} turns it reads ${f(Number(Q.cells[0]))}, not 1: ${f(T)} is not prime.`;
   else if(r==="wil")v=` Wheel ${f(T)} has one cell.''')
rep(' wil:"The wheel that is proved.',' luc:"Proved and fast, with a catch. Wheel n has one cell that is multiplied by a step a at every turn (a = 2, 3, 4 and so on, until one works). Like the doubling wheel it can jump. The doubling wheel only asks whether the cell reads 1 again after n − 1 turns, and that can be faked: 341 does it. This wheel asks more. It must be home after n − 1 turns and at none of the check turns (n − 1)/q, where q runs through the primes that divide n − 1. Then turn n − 1 is the first time the wheel is home, so the wheel passes through n − 1 different positions, and only a prime has room for that many. This is a proof (Lucas, 1876), and anyone can check it again with a few jumps. The catch: you must know the primes that divide n − 1. For the numbers on this page that is easy. For a number of a thousand digits it is usually out of reach, unless the number was built for it, like k × 2^m + 1; many record primes of that form were proved with this idea (Proth). Under Machine you can try 3*2^2208+1 or 2^16+1; for 2^521-1 the wheel has to give up, because n − 1 does not come apart.",\n wil:"The wheel that is proved.')
rep('machine 13 is proved, and slow:','machine 13 is proved and slow, and machine 14 is proved and fast when n − 1 can be taken apart:')
open('prime3.html','w',encoding='utf-8').write(s); print('patched',len(s))
