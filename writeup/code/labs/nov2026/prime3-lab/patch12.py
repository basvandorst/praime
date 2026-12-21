import re,sys
p='prime3.html'; s=open(p).read()
def rep(old,new,count=1):
    global s
    assert s.count(old)>=1,old[:80]
    if count==1: assert s.count(old)==1,(s.count(old),old[:80])
    s=s.replace(old,new)
rep('''      <option value="finder">11. Mersenne finder (prime wheels, then wheels that fit)</option>''','''      <option value="finder">11. Mersenne finder (prime wheels, then wheels that fit)</option>
      <option value="pascal">12. Pascal's wheel (one wheel decides)</option>''')
rep('''    <div class="ctl wide"><span class="lab">How many: 1 to''','''    <div class="ctl wide" id="pasCtl" style="display:none"><label for="pasN">Test a number of your own on Pascal's wheel</label><div class="row"><input id="pasN" type="text" value="2^127-1" autocomplete="off" spellcheck="false" aria-label="Number to test" style="flex:1;min-width:0;background:#0e1828;color:#edf4ff;border:1px solid #40536d;border-radius:7px;padding:6px 8px;font:inherit"><button id="pasGo" type="button">Test</button></div><p class="note" id="pasOut" aria-live="polite" style="margin:6px 0 0"></p></div>
    <div class="ctl wide"><span class="lab">How many: 1 to''')
rep('''slip:"slip",ll:"ll"},POSM=["double","fib","pclock","accel","square","flip","slip","pattern"];''','''slip:"slip",ll:"ll",pascal:"pascal"},POSM=["double","fib","pclock","accel","square","flip","slip","pattern","pascal"];
const PAS=new Map();
function pasRing(n){for(let r=5;r<400;r++){const m=Number(n%BigInt(r));if(gcd(m,r)!==1)continue;if(m*m%r!==1)return r;}return 0;}
function pasTest(n){const r=pasRing(n);if(!r)return{r:0,cells:[],j:0,ok:false};let cur=new Array(r).fill(0n);cur[0]=1n%n;cur[1]=1n%n;const bits=n.toString(2);
 for(let i=1;i<bits.length;i++){const t=new Array(r).fill(0n);for(let x=0;x<r;x++){const a=cur[x];if(a===0n)continue;let k=(2*x)%r;t[k]+=a*a;for(let y=x+1;y<r;y++){const b=cur[y];if(b===0n)continue;k=(x+y)%r;t[k]+=2n*a*b;}}
  for(let k=0;k<r;k++)t[k]%=n;
  if(bits[i]==="1"){const u=new Array(r);for(let k=0;k<r;k++)u[k]=(t[k]+t[(k+r-1)%r])%n;cur=u;}else cur=t;}
 const j=Number(n%BigInt(r));let ok=true;for(let k=0;k<r;k++)if(cur[k]!==(k===0||k===j?1n%n:0n))ok=false;
 return{r,cells:cur,j,ok};}
function pasOk(k){let v=PAS.get(k);if(v===undefined){v=pasTest(BigInt(k));PAS.set(k,v);}return v;}
function pasParse(t){t=t.replace(/[\\s,_]/g,"").replace(/−/g,"-");const m=/^(\\d{1,6})\\^(\\d{1,5})([+-]\\d{1,18})?$/.exec(t);if(m){if(Number(m[2])*Math.log10(Math.max(2,Number(m[1])))>2000)return null;return BigInt(m[1])**BigInt(m[2])+BigInt(m[3]||0);}return /^\\d{1,2000}$/.test(t)?BigInt(t):null;}
function pasShow(){const out=$("pasOut"),n=pasParse($("pasN").value);if(n===null||n<2n){out.textContent="Type a whole number of at most 2,000 digits, 2 or larger, such as 1000003 or 2^521-1.";return;}
 const d=n.toString().length,name=d>27?"This number of "+d.toLocaleString("en-US")+" digits":n.toLocaleString("en-US");if(n>2n&&n%2n===0n){out.textContent=name+" is even: not prime.";return;}
 out.textContent="Turning the ring…";setTimeout(()=>{const t0=performance.now(),Q=pasTest(n),ms=Math.max(1,Math.round(performance.now()-t0)),tm=ms.toLocaleString("en-US")+" ms",small=n<(1n<<64n);
  if(!Q.r)out.textContent=name+" fits every ring up to 400 cells, so this machine cannot test it.";
  else if(Q.ok)out.innerHTML=`<span style="color:var(--green);font-weight:600">${name}: the ring of ${Q.r} cells is home (${tm}). ${small?"Prime: below 2<sup>64</sup> no odd number that is not prime comes home on a ring it does not fit.":"Prime, or the first number ever to fool this wheel: below 2<sup>64</sup> none does, and nobody has proved that none ever will."}</span>`;
  else out.textContent=`${name}: the ring of ${Q.r} cells is not home (${tm}). Certainly not prime: every prime comes home.`;},30);}''')
rep('''case"square":return(T%k)*(T%k)%k;''','''case"square":return(T%k)*(T%k)%k;case"pascal":return T<k?T:pasOk(k).ok?0:k-1;''')
rep('''L.top=S.v==="pattern"?58:0;L.H=L.rows*L.cell*(S.v==="drums"?0.62:1)+10+(S.v==="pattern"?58+56:0);''','''L.top=S.v==="pattern"?58:S.v==="pascal"?84:0;L.H=L.rows*L.cell*(S.v==="drums"?0.62:1)+10+(S.v==="pattern"?58+56:S.v==="pascal"?84:0);''')
rep('''function draw(){const L=S.L,''','''function drawPas(L,W,T){const f=x=>x.toLocaleString("en-US"),on=T>=2&&T<=S.N,Q=on?pasOk(T):null,ok=on&&Q.ok;
 ctx.fillStyle=ok?"#0f3a2e":"#121e30";ctx.strokeStyle=ok?C.home:C.line;ctx.lineWidth=ok?2:1;ctx.beginPath();ctx.rect(6,6,W-12,72);ctx.fill();ctx.stroke();
 if(!on){label(T<2?"Wheel 2 decides at tick 2":"Every wheel has decided",W/2,42,Math.min(16,W*0.042),C.muted);return;}
 label("wheel "+f(T)+" · ring of "+Q.r+" cells",16,22,Math.min(14,W*0.037),C.muted,"left");label(ok?"PRIME":"not prime",W-16,22,Math.min(15,W*0.04),ok?C.home:C.mers,"right");
 const cw=Math.min(64,(W-28)/Q.r),x0=(W-cw*Q.r)/2;for(let i=0;i<Q.r;i++){const must=i===0||i===Q.j,v=Q.cells[i],good=v===(must?1n%BigInt(T):0n);ctx.fillStyle=good?(must?"#14503c":"#16243a"):"#4a1d2a";ctx.strokeStyle=must?C.mers:C.line;ctx.lineWidth=must?2:1;ctx.beginPath();ctx.rect(x0+i*cw+2,36,cw-4,34);ctx.fill();ctx.stroke();label(f(Number(v)),x0+i*cw+cw/2,53,Math.max(8,Math.min(15,cw*0.36)),good?(must?C.home:C.muted):"#fca5a5");}}
function draw(){const L=S.L,''')
rep('''if(S.v==="pattern")drawPat(L,W,c,td,T,G);}''','''if(S.v==="pattern")drawPat(L,W,c,td,T,G);if(S.v==="pascal")drawPas(L,W,T);}''',count=2)
rep(''' else{let v="";if(r==="double")v=''',''' else if(r==="pascal"){const on=T>=2&&T<=S.N,m=Math.min(T,S.N);let np=0,bad=0;for(let k=2;k<=m;k++){const o=pasOk(k).ok;if(o)np++;if(o!==isPn(k))bad++;}let v;
  if(T<2)v=" Wheel 2 decides at tick 2.";else if(!on)v=" Every wheel has decided.";else{const Q=pasOk(T);v=` Wheel ${f(T)} has a ring of ${Q.r} cells. After ${f(T)} turns the ring reads ${Q.cells.map(x=>f(Number(x))).join(", ")}. ${Q.ok?`<span class="g">A 1 in cell 0 and in cell ${Q.j}, nothing else: home, so ${f(T)} is prime.</span>`:`That is not a single 1 in cell 0 and in cell ${Q.j}: ${f(T)} is not prime.`}`;}
  s=`Tick <b>${f(T)}</b>.${v} Lamps lit so far: <b>${f(np)}</b>. Mistakes so far: <b>${bad}</b>.`;}
 else{let v="";if(r==="double")v=''')
rep('''function fresh(){$("patCtl").style.display=S.ui==="pattern"?"":"none";''','''function fresh(){$("patCtl").style.display=S.ui==="pattern"?"":"none";$("pasCtl").style.display=S.ui==="pascal"?"":"none";''')
rep('''$("pat").addEventListener("change",e=>{S.pat=e.target.value;fresh();});''','''$("pat").addEventListener("change",e=>{S.pat=e.target.value;fresh();});
$("pasGo").addEventListener("click",pasShow);$("pasN").addEventListener("keydown",e=>{if(e.key==="Enter")pasShow();});''')
rep('''setSpeed(17);$("patCtl").style.display=S.ui==="pattern"?"":"none";''','''setSpeed(17);$("patCtl").style.display=S.ui==="pattern"?"":"none";$("pasCtl").style.display=S.ui==="pascal"?"":"none";''')
rep(''' flip:"All wheels turn together''',''' pascal:"One wheel decides. Wheel n carries a ring of r cells and starts with a 1 in cell 0. One turn: every cell becomes itself plus the cell before it, and only the remainder after division by n is kept. This is Pascal's triangle wound around a ring. After n turns the ring of a prime reads a 1 in cell 0, a 1 in cell n mod r and nothing else; that is proved. The wheel is then home and its lamp stays on. The ring is chosen so that n does not fit it: r is the smallest number that has no factor in common with n and for which n × n does not leave remainder 1. On a ring that fits, a number that is not prime can come home (219,781 does on 5 cells). On a ring that does not fit, PASCLAIM",
 flip:"All wheels turn together''')
open(p,'w').write(s)
print('ok',len(s))
