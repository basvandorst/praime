p='prime3.html'; s=open(p).read()
def rep(old,new,cnt=1):
    global s
    assert s.count(old)==cnt,(s.count(old),old[:70]); s=s.replace(old,new)
rep('''      <option value="pascal">10. Pascal's wheel (one wheel decides)</option>''','''      <option value="pascal">10. Pascal's wheel (one wheel decides)</option>
      <option value="duo">11. Two-cell wheel (the smallest wheel that decides)</option>''')
rep('''<label for="pasN">Test a number of your own on Pascal's wheel</label>''','''<label for="pasN">Test a number of your own on this wheel</label>''')
rep('''ll:"ll",pascal:"pascal"},POSM=["double","fib","pclock","accel","square","flip","slip","pattern","pascal"];''','''ll:"ll",pascal:"pascal",duo:"duo"},POSM=["double","fib","pclock","accel","square","flip","slip","pattern","pascal","duo"];
const DUO=new Map(),DSP=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199];
function duoTest(n){if(n===2n)return{r:2,c:0,cells:[],ok:true,msg:"2 is the only even prime: let through by hand"};if(n%2n===0n)return{r:2,c:0,cells:[],ok:false,msg:"even: turned away"};
 let c=0;for(const q of DSP){const m=Number(n%BigInt(q));if(m===0){if(n===BigInt(q))continue;return{r:2,c:0,cells:[],ok:false,msg:"divisible by "+q+": turned away"};}let j=powmod(m,(q-1)/2,q)===1?1:-1;if(q%4===3&&n%4n===3n)j=-j;if(j===-1){c=q;break;}}
 if(!c)return{r:2,c:0,cells:[],ok:false,msg:"fits every step up to 199: turned away"};const cc=BigInt(c);let a=1n%n,b=1n%n;const bits=n.toString(2);
 for(let i=1;i<bits.length;i++){const a2=(a*a+cc*b*b)%n,b2=(2n*a*b)%n;a=a2;b=b2;if(bits[i]==="1"){const na=(a+cc*b)%n;b=(a+b)%n;a=na;}}
 return{r:2,c,cells:[a,b],ok:a===1n%n&&b===n-1n,msg:""};}
function oneOk(k){if(S.v!=="duo")return pasOk(k);let v=DUO.get(k);if(v===undefined){v=duoTest(BigInt(k));DUO.set(k,v);}return v;}''')
rep('''case"pascal":return T<k?T:pasOk(k).ok?0:k-1;''','''case"pascal":case"duo":return T<k?T:oneOk(k).ok?0:k-1;''')
rep('''L.top=S.v==="pattern"?58:S.v==="pascal"?84:0;''','''L.top=S.v==="pattern"?58:S.v==="pascal"||S.v==="duo"?84:0;''')
rep('''(S.v==="pattern"?58+56:S.v==="pascal"?84:0);''','''(S.v==="pattern"?58+56:S.v==="pascal"||S.v==="duo"?84:0);''')
i=s.index('function drawPas(L,W,T){'); j=s.index('function draw(){const L=S.L,')
s=s[:i]+'''function drawPas(L,W,T){const f=x=>x.toLocaleString("en-US"),duo=S.v==="duo",on=T>=2&&T<=S.N,Q=on?oneOk(T):null,ok=on&&Q.ok;
 ctx.fillStyle=ok?"#0f3a2e":"#121e30";ctx.strokeStyle=ok?C.home:C.line;ctx.lineWidth=ok?2:1;ctx.beginPath();ctx.rect(6,6,W-12,72);ctx.fill();ctx.stroke();
 if(!on){label(T<2?"Wheel 2 decides at tick 2":"Every wheel has decided",W/2,42,Math.min(16,W*0.042),C.muted);return;}
 label(duo?"wheel "+f(T)+(Q.c?" · two cells, step "+Q.c:""):"wheel "+f(T)+" · ring of "+Q.r+" cells",16,22,Math.min(14,W*0.037),C.muted,"left");label(ok?"PRIME":"not prime",W-16,22,Math.min(15,W*0.04),ok?C.home:C.mers,"right");
 const nc=Q.cells.length;if(!nc){label(Q.msg,W/2,53,Math.min(14,W*0.037),C.muted);return;}
 const B=BigInt(T),cw=Math.min(64,(W-28)/nc),x0=(W-cw*nc)/2;for(let i=0;i<nc;i++){const must=duo||i===0||i===Q.j,v=Q.cells[i],good=v===(duo?(i===0?1n%B:B-1n):must?1n%B:0n);ctx.fillStyle=good?(must?"#14503c":"#16243a"):"#4a1d2a";ctx.strokeStyle=must?C.mers:C.line;ctx.lineWidth=must?2:1;ctx.beginPath();ctx.rect(x0+i*cw+2,36,cw-4,34);ctx.fill();ctx.stroke();label(duo&&i===1&&good?"−1":f(Number(v)),x0+i*cw+cw/2,53,Math.max(8,Math.min(15,cw*0.36)),good?(must?C.home:C.muted):"#fca5a5");}}
'''+s[j:]
rep('''if(S.v==="pascal")drawPas(L,W,T);}''','''if(S.v==="pascal"||S.v==="duo")drawPas(L,W,T);}''',2)
i=s.index(''' else if(r==="pascal"){const on=T>=2&&T<=S.N'''); j=s.index(''' else{let v="";if(r==="double")v=''')
s=s[:i]+''' else if(r==="pascal"||r==="duo"){const on=T>=2&&T<=S.N,m=Math.min(T,S.N);let np=0,bad=0;for(let k=2;k<=m;k++){const o=oneOk(k).ok;if(o)np++;if(o!==isPn(k))bad++;}let v;
  if(T<2)v=" Wheel 2 decides at tick 2.";else if(!on)v=" Every wheel has decided.";else{const Q=oneOk(T);
   if(r==="duo")v=!Q.cells.length?` Wheel ${f(T)}: ${Q.msg}.`:` Wheel ${f(T)} has two cells and step ${Q.c}, the smallest odd prime that ${f(T)} does not fit. After ${f(T)} turns the cells read ${f(Number(Q.cells[0]))} and ${f(Number(Q.cells[1]))}. ${Q.ok?`<span class="g">That is 1 and −1: home, so ${f(T)} is prime.</span>`:`That is not 1 and −1 (${f(T-1)}): ${f(T)} is not prime.`}`;
   else v=` Wheel ${f(T)} has a ring of ${Q.r} cells. After ${f(T)} turns the ring reads ${Q.cells.map(x=>f(Number(x))).join(", ")}. ${Q.ok?`<span class="g">A 1 in cell 0 and in cell ${Q.j}, nothing else: home, so ${f(T)} is prime.</span>`:`That is not a single 1 in cell 0 and in cell ${Q.j}: ${f(T)} is not prime.`}`;}
  s=`Tick <b>${f(T)}</b>.${v} Lamps lit so far: <b>${f(np)}</b>. Mistakes so far: <b>${bad}</b>.`;}
'''+s[j:]
rep('''$("pasCtl").style.display=S.ui==="pascal"?"":"none";''','''$("pasCtl").style.display=S.ui==="pascal"||S.ui==="duo"?"":"none";$("pasOut").textContent="";''',2)
i=s.index(''' out.textContent="Turning the ring…";'''); j=s.index('''function pasOk(k)''') if s.index('''function pasOk(k)''')>i else None
k2=s.index('''},30);}''',i)+len('''},30);}''')
s=s[:i]+''' out.textContent="Turning…";setTimeout(()=>{const duo=S.ui==="duo",t0=performance.now(),Q=duo?duoTest(n):pasTest(n),ms=Math.max(1,Math.round(performance.now()-t0)),tm=ms.toLocaleString("en-US")+" ms",small=n<(1n<<64n),what=duo?(Q.c?"the two cells with step "+Q.c:"the two-cell wheel"):"the ring of "+Q.r+" cells",G=t=>`<span style="color:var(--green);font-weight:600">${t}</span>`;
  if(duo&&!Q.cells.length)out.innerHTML=Q.ok?G(name+": "+Q.msg+"."):name+": "+Q.msg+". Not prime.";
  else if(!Q.r)out.textContent=name+" fits every ring up to 400 cells, so this machine cannot test it.";
  else if(Q.ok)out.innerHTML=G(`${name}: ${what} ${duo?"are":"is"} home (${tm}). ${duo?"Prime, or the first number ever to fool this wheel: none is known.":small?"Prime: below 2<sup>64</sup> no odd number that is not prime comes home on a ring it does not fit.":"Prime, or the first number ever to fool this wheel: below 2<sup>64</sup> none does, and nobody has proved that none ever will."}`);
  else out.textContent=`${name}: ${what} ${duo?"are":"is"} not home (${tm}). Certainly not prime: every prime comes home.`;},30);}'''+s[k2:]
rep(''' pascal:"One wheel decides.''',''' duo:"The smallest wheel that decides. Wheel n has two cells, a and b, and a step c: the smallest odd prime that n does not fit, which means that c is not a square in the arithmetic of remainders after division by n (for c = 5 these are the numbers that leave 2 or 3 after division by 5). Both cells start at 1. One turn: a becomes a + c × b and b becomes a + b, and only the remainders after division by n are kept. With c = 5 this is the Fibonacci wheel in other clothes. After n turns the cells of a prime read 1 and −1; that is proved. No number that is not prime is known to do the same. DUOCLAIM Even numbers and numbers that share a factor with a step are turned away. Under Machine you can test a number of your own, up to 2,000 digits.",
 pascal:"One wheel decides.''')
open(p,'w').write(s); print('ok',len(s))
