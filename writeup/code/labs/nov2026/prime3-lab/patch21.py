import json
s=open('prime3.html',encoding='utf-8').read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(a[:70],s.count(a))
    s=s.replace(a,b)
rep('<option value="ec">16. Curve wheel (proved for every number: choose the wheel size)</option>','<option value="ec">16. Curve wheel (proved for every number: choose the wheel size)</option>\n      <option value="ch">17. Chain of wheels (proved and fast, for every number we tried)</option>')
rep('np:"np",ec:"ec"}','np:"np",ec:"ec",ch:"ch"}')
rep('"np","ec"]','"np","ec","ch"]')
rep('||S.v==="np"||S.v==="ec")','||S.v==="np"||S.v==="ec"||S.v==="ch")',5)
rep('||S.ui==="np"||S.ui==="ec")','||S.ui==="np"||S.ui==="ec"||S.ui==="ch")',2)
rep('||r==="np"||r==="ec"','||r==="np"||r==="ec"||r==="ch"')
rep('case"np":case"ec":return','case"np":case"ec":case"ch":return')
data=[[str(r[0]),r[2]] for r in json.load(open('tour/classpoly.json'))]
chain=open('chain.js',encoding='utf-8').read().replace('__CHD__',json.dumps(data,separators=(',',':')))
assert '//' not in chain and '/*' not in chain
js=chain+'''const CHC=new Map(),CHM={k:0,v:[]};
function chOne(k){let v=CHC.get(k);if(v===undefined){v={cells:[],msg:"",R:chTest(BigInt(k),30n,{quick:true})};v.ok=v.R.ok;CHC.set(k,v);}return v;}
function chMenu(T){if(CHM.k!==T){CHM.k=T;const N=BigInt(T),menu=[];if(N>=30n&&(N&1n)&&chSprp(N)){try{chCands(N,false,{pm:true,ec:true,h:4},menu);}catch(e){}}CHM.v=menu;}return CHM.v;}
function chFac(n){const o=[];for(let d=2;d*d<=n;d++){let e=0;while(n%d===0){n/=d;e++;}if(e)o.push(d.toLocaleString("en-US")+(e>1?String(e).replace(/\\d/g,c=>"⁰¹²³⁴⁵⁶⁷⁸⁹"[c]):""));}if(n>1)o.push(n.toLocaleString("en-US"));return o.join(" × ");}
function chShort(v){const t=v.toString();return t.length>24?t.slice(0,10)+"…"+t.slice(-6)+" ("+t.length+" digits)":v.toLocaleString("en-US");}
function chWhy(R,T){const f=x=>x.toLocaleString("en-US");if(R.small)return R.ok?"small enough to check by hand: no divisor up to "+Math.floor(Math.sqrt(T)):"small enough to check by hand: it has a divisor";if(R.even)return"even: turned away";
 if(R.comp==="doubling")return"turned away by the doubling wheel before any wheel is chosen";if(R.comp)return"fools the doubling wheel, but a turn that every prime makes fails";if(R.und)return"no chain found: not decided";const st=R.steps[0];
 if(st.t==="n-1")return"chosen: one cell with "+f(T-1)+" positions = "+chFac(T-1);if(st.t==="n+1")return"chosen: two cells, round trip of "+f(T+1)+" turns = "+chFac(T+1);return"chosen: a curve wheel with "+chShort(st.m)+" positions = "+chShort(st.m/st.q)+" × "+chShort(st.q);}
function drawCh(W,T){const f=x=>x.toLocaleString("en-US"),on=T>=2&&T<=S.N,Q=on?oneOk(T):null,ok=on&&Q.ok;ctx.fillStyle=ok?"#0f3a2e":"#121e30";ctx.strokeStyle=ok?C.home:C.line;ctx.lineWidth=ok?2:1;ctx.beginPath();ctx.rect(6,6,W-12,72);ctx.fill();ctx.stroke();
 if(!on){label(T<2?"Wheel 2 decides at tick 2":"Every wheel has decided",W/2,42,Math.min(16,W*0.042),C.muted);return;}
 const R=Q.R,menu=chMenu(T),st=R.steps?R.steps[0]:null,good=menu.filter(e=>e.q!==0n).length;label("wheel "+f(T)+(menu.length?" · "+menu.length+(W<600?" sizes on offer":" wheel sizes on offer, "+good+" come apart"):""),16,22,Math.min(14,W*0.037),C.muted,"left");label(ok?"PRIME":"not prime",W-16,22,Math.min(15,W*0.04),ok?C.home:C.mers,"right");
 label(chWhy(R,T),W/2,53,Math.min(14,W*0.035),ok?C.text:C.muted);const y0=100,H=92,yb=y0+H-20;label(W<600?"wheel sizes on offer: tall green comes apart, yellow is chosen":"the wheel sizes on offer, from n + 1 − 2√n to n + 1 + 2√n: tall green comes apart, yellow is chosen",8,91,Math.min(11,W*0.029),C.muted,"left");ctx.fillStyle="#0b1422";ctx.fillRect(6,y0,W-12,H);
 if(!menu.length){label(R.small?"numbers below 30 are checked by hand":"no wheel is needed: the number is turned away first",W/2,y0+H/2,Math.min(13,W*0.034),C.muted);}
 else{const w=2*Math.sqrt(T),lo=T+1-w,hi=T+1+w,X=m=>14+(W-28)*(m-lo)/(hi-lo);ctx.fillStyle=C.line;ctx.fillRect(10,yb,W-20,1);
  for(const e of menu){const m=Number(e.m),ch=st&&(st.t==="ec"?e.kind==="ec"&&e.m===st.m:e.kind===st.t),h=ch?64:e.q!==0n?44:18;ctx.fillStyle=ch?C.mers:e.q!==0n?C.home:"#5b6b84";ctx.fillRect(X(m)-(ch?1.5:1),yb-h,ch?3:2,h);}
  label(f(Math.ceil(lo)),12,yb+10,Math.min(10,W*0.027),C.muted,"left");label(f(Math.floor(hi)),W-12,yb+10,Math.min(10,W*0.027),C.muted,"right");label("n − 1, n + 1",X(T),yb+10,Math.min(10,W*0.027),C.muted);}
 ctx.fillStyle=ok?C.home:"#c2566b";ctx.fillRect(6,y0+H+4,W-12,10);}
function chLine(n,name,R,tm){const G=t=>`<span style="color:var(--green);font-weight:600">${t}</span>`,need=q=>q<CHL?chShort(q)+" is prime (no divisor up to its square root)":"Prime if "+chShort(q)+" is";
 if(R.small)return R.ok?G(`${name} is prime: no divisor up to its square root (${tm}).`):`${name} has a small divisor. Certainly not prime.`;if(R.comp==="doubling")return`${name}: the doubling wheel (machine 7) is not home, so no wheel has to be chosen (${tm}). Certainly not prime.`;
 if(R.comp)return`${name} fools the doubling wheel, but in the search a turn failed that every prime makes (${tm}). Certainly not prime.`;if(R.und)return`${name} passes the doubling wheel, so it is probably prime, but no chain of wheels was found with the 97 families of curves on this page (${tm}). Not decided here.`;
 const rows=R.steps.map((s,i)=>{const N=chShort(s.N),big=s.f?s.f.map(x=>x[0]).filter(q=>q>=CHL):[],chk=s.f?s.f.map(x=>chShort(x[0])).join(", "):"",tail=s.f?(big.length?"Prime if "+big.map(chShort).join(" and ")+(big.length>1?" are":" is"):"The check numbers are small primes: prime")+".":"";
  if(s.t==="td")return`${i+1}. ${N} is prime: no divisor up to its square root.`;if(s.t==="n-1")return`${i+1}. ${N}: one cell with n − 1 positions. Home after n − 1 turns and not at the check turns for ${chk}. ${tail}`;
  if(s.t==="n+1")return`${i+1}. ${N}: two cells with step ${s.c}. The round trip of n + 1 turns is finished, and not at the check turns for ${chk}. ${tail}`;
  return`${i+1}. ${N}: a curve wheel (family ${s.D}) with m = ${chShort(s.m)} positions, m = ${chShort(s.m/s.q)} × ${chShort(s.q)}. Home after m turns and not after ${chShort(s.m/s.q)} turn${s.m===s.q?"":"s"}. ${need(s.q)}.`;});
 return G(`${name} is prime, and this is a proof: a chain of ${R.steps.length} wheel${R.steps.length>1?"s":""} (${tm}).`)+"<br>"+rows.join("<br>");}
'''
rep('const ECC=new Map();',js+'const ECC=new Map();')
rep('function oneOk(k){if(S.v==="ec"){','function oneOk(k){if(S.v==="ch")return chOne(k);if(S.v==="ec"){')
rep('function drawPas(L,W,T){','function drawPas(L,W,T){if(S.v==="ch"){drawCh(W,T);return;}')
rep(' if(S.ui==="ec"){if(n>3000000n){',''' if(S.ui==="ch"){out.textContent="Searching for a chain of wheels…";setTimeout(()=>{const t0=performance.now(),R=d>150?chTest(n,CHL,{ec:false,deep:false}):chTest(n),tm=Math.max(1,Math.round(performance.now()-t0)).toLocaleString("en-US")+" ms";if(d>150&&R.und)out.textContent=name+" passes the doubling wheel, so it is probably prime. Neither n − 1 nor n + 1 comes apart, and the curve wheels on this page stop at 150 digits, because a longer number takes minutes in a browser ("+tm+"). The same idea, with many more families of curves, has proved a number of 109,297 digits.";else out.innerHTML=chLine(n,name,R,tm);},30);return;}
 if(S.ui==="ec"){if(n>3000000n){''')
rep('''   if(r==="ec")v=!Q.cells.length?''','''   if(r==="ch"){const R=Q.R,M=chMenu(T),st=R.steps?R.steps[0]:null;v=` Wheel ${f(T)}: ${chWhy(R,T)}.`+(Q.ok&&st&&st.t!=="td"?` It could choose among ${M.length} wheel sizes: n − 1, n + 1 and the curve wheels. The wheel is home after all its turns and at no check turn (for ${st.f?st.f.map(x=>f(Number(x[0]))).join(", "):f(Number(st.q))}). <span class="g">${f(T)} is prime, and this is a proof.</span> Small numbers never need a curve; a number of 100 digits does, and a chain of them: type one under Machine.`:Q.ok?` <span class="g">${f(T)} is prime.</span>`:` ${f(T)} is not prime.`);}
   else if(r==="ec")v=!Q.cells.length?''')
rep(' ec:"The wheel whose size you can choose.',' ch:"Machines 14, 15 and 16 in one, with the counting taken out. A number n has more wheels than one: one cell with n − 1 positions (machine 14), two cells with a round trip of n + 1 turns (machine 15), and curve wheels (machine 16), whose number of positions m lies between n + 1 − 2√n and n + 1 + 2√n. Machine 16 counts m, and that is slow. For some families of curves m can be worked out from n at once, without counting (Atkin and Morain); this page carries 97 such families. The picture shows every wheel size on offer for the wheel that decides now. The machine takes a size that comes apart as m = c × q with q a large prime, and checks that the wheel is home after m turns and not after c turns. Then n is prime if q is. So it starts again with q, which is smaller: a chain of wheels, down to a number that is small enough to check by division. Every link is a proof, so the chain is a proof. This is the only machine on the page that is proved, fast, and has worked for every number we gave it: type a number of 100 digits in the box under Machine. Two limits, said plainly. It is a search, and nobody has proved that the search always succeeds quickly; with the 97 families here it sometimes finds no chain above 100 digits. And it is not one small wheel but a chain of them. The method is known as elliptic curve primality proving. Wheels up to 5,000 never need a curve, because n − 1 always comes apart for a small n.",\n ec:"The wheel whose size you can choose.')
open('prime3.html','w',encoding='utf-8').write(s); print('patched',len(s))

# afterwards, by hand: header sentence
# 'and machine 16 chooses a wheel whose size can be taken apart:' -> 'machine 16 chooses a wheel whose size can be taken apart, and machine 17 makes a chain of such wheels that proves a number of 100 digits in about a second:'
