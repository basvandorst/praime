s=open('prime3.html',encoding='utf-8').read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(a[:70],s.count(a))
    s=s.replace(a,b)
rep('<option value="ch">17. Chain of wheels (proved and fast, for every number we tried)</option>','<option value="ch">17. Chain of wheels (proved and fast, for every number we tried)</option>\n      <option value="rc">18. Two cells with a receipt (2^p − 1: a test that can be checked without doing it again)</option>')
rep('ec:"ec",ch:"ch"}','ec:"ec",ch:"ch",rc:"rc"}')
rep('"np","ec","ch"]','"np","ec","ch","rc"]')
rep('||S.v==="ec"||S.v==="ch")','||S.v==="ec"||S.v==="ch"||S.v==="rc")',5)
rep('||S.ui==="ec"||S.ui==="ch")','||S.ui==="ec"||S.ui==="ch"||S.ui==="rc")',2)
rep('||r==="ec"||r==="ch"','||r==="ec"||r==="ch"||r==="rc"')
rep('case"ec":case"ch":return','case"ec":case"ch":case"rc":return')
rc=open('receipt.js',encoding='utf-8').read()
assert '//' not in rc and '/*' not in rc
js=rc+'''const RCM=new Map();
function rcShowK(T){return Math.max(rcK(T),Math.min(6,Math.floor(Math.log2(Math.max(2,(T-2)/4)))));}
function rcOne(k){let v=RCM.get(k);if(v===undefined){v={cells:[],msg:"",ok:false,ran:false,q:0};const f=x=>x.toLocaleString("en-US");
  if(k<2){v.why="2^1 − 1 = 1 is not prime";}else if(k===2){v.ok=true;v.why="2² − 1 = 3 is prime: let through by hand";}else if(!isPn(k)){let d=2;while(k%d)d++;v.why=f(k)+" = "+d+" × "+f(k/d)+", so 2^"+f(k)+" − 1 has the factor 2^"+d+" − 1: no turn is needed";}
  else{let q=0;if(k>22)for(let j=1;j<=400&&!q;j++){const c=2*j*k+1;if((c%8===1||c%8===7)&&powmod(2,k,c)===1)q=c;}
   if(q){v.q=q;v.why="the small wheel with "+f(q)+" teeth fits 2^"+f(k)+" − 1 (a factor): no turn is needed";}else{v.ran=true;v.ok=rcLL(k);v.why="two cells, squared "+f(k-2)+" times: the first cell reads "+(v.ok?"0":"something else");}}RCM.set(k,v);}return v;}
function drawRc(W,T){const f=x=>x.toLocaleString("en-US"),on=T>=2&&T<=S.N,Q=on?oneOk(T):null,ok=on&&Q.ok;ctx.fillStyle=ok?"#0f3a2e":"#121e30";ctx.strokeStyle=ok?C.home:C.line;ctx.lineWidth=ok?2:1;ctx.beginPath();ctx.rect(6,6,W-12,72);ctx.fill();ctx.stroke();
 if(!on){label(T<2?"Wheel 2 decides at tick 2":"Every wheel has decided",W/2,42,Math.min(16,W*0.042),C.muted);return;}
 label("wheel "+f(T)+" decides 2^"+f(T)+" − 1",16,22,Math.min(14,W*0.037),C.muted,"left");label(ok?"PRIME":"not prime",W-16,22,Math.min(15,W*0.04),ok?C.home:C.mers,"right");label(Q.why,W/2,53,Math.min(13,W*0.03),ok?C.text:C.muted);
 const y0=100,H=92;ctx.fillStyle="#0b1422";ctx.fillRect(6,y0,W-12,H);
 if(!Q.ran||T<8){label(W<600?"the receipt":"the strip of turns, folded in half again and again: the checker turns only the green piece",8,91,Math.min(11,W*0.029),C.muted,"left");label(Q.ran?"too short to fold":"no test, so no receipt",W/2,y0+H/2,Math.min(13,W*0.034),C.muted);}
 else{const k=rcShowK(T),hs=[T-2].concat(rcHalves(T-2,k)),rh=Math.min(14,(H-10)/(k+1)),bw=W-24-(W<600?70:150);label(W<600?"the turns, folded in half "+k+" times":"the strip of "+f(T-2)+" turns, folded in half "+k+" times: the checker turns only the green piece",8,91,Math.min(11,W*0.029),C.muted,"left");
  for(let i=0;i<=k;i++){const w=Math.max(2,bw*hs[i]/hs[0]),y=y0+5+i*rh;ctx.fillStyle=i===k?C.home:"#3a4c68";ctx.fillRect(12,y,w,rh-3);if(i===0||i===k)label(f(hs[i])+" turns"+(i===k&&W>=600?" for the checker":""),18+w,y+(rh-3)/2,Math.min(11,W*0.029),i===k?C.home:C.muted,"left");}}
 ctx.fillStyle=ok?C.home:"#c2566b";ctx.fillRect(6,y0+H+4,W-12,10);}
function rcLine(p,name){const L=x=>x.toLocaleString("en-US"),G=t=>`<span style="color:var(--green);font-weight:600">${t}</span>`,ms=x=>L(Math.max(1,Math.round(x)))+" ms",k=rcK(p),F=rcFull(p,k);
 return(F.prime?G(`${name} is prime: the two cells were squared ${L(F.T)} times and the first cell reads 0 (${ms(F.tt)}). That is the Lucas–Lehmer test, a proof.`):`${name}: the two cells were squared ${L(F.T)} times and the first cell does not read 0 (${ms(F.tt)}). Certainly not prime.`)
  +`<br>Receipt: ${k} numbers, made from ${L(F.saved)} positions that were kept during the test (${ms(F.tb)}).<br>Check of the receipt: ${L(F.turns)} turns and ${2*k} small powers instead of ${L(F.T)} turns (${ms(F.tc)}): ${F.ok?"accepted":"REJECTED"}. The check was ${(F.tt/Math.max(0.05,F.tc)).toFixed(F.tt/F.tc<10?1:0)} times faster than the test.<br>What the receipt shows: the turns were made. What it cannot stop: someone who made them and then reports a changed result. See “A test with a receipt” in the results below.`;}
'''
rep('const ECC=new Map();',js+'const ECC=new Map();')
rep('function oneOk(k){if(S.v==="ch")return chOne(k);','function oneOk(k){if(S.v==="rc")return rcOne(k);if(S.v==="ch")return chOne(k);')
rep('function drawPas(L,W,T){if(S.v==="ch"){drawCh(W,T);return;}','function drawPas(L,W,T){if(S.v==="ch"){drawCh(W,T);return;}if(S.v==="rc"){drawRc(W,T);return;}')
rep(' if(S.ui==="ch"){out.textContent="Searching for a chain of wheels…";',''' if(S.ui==="rc"){const N1=n+1n;if(N1&n){out.textContent="This machine tests numbers of the form 2^p − 1 only. Type one, such as 2^9689-1.";return;}const p=N1.toString(2).length-1,nm="2^"+p.toLocaleString("en-US")+" − 1";if(p===2){out.textContent="3 is prime: let through by hand.";return;}
  if(!isPn(p)){let dd=2;while(p%dd)dd++;out.textContent=nm+": the exponent is "+dd+" × "+(p/dd).toLocaleString("en-US")+", so the number has the factor 2^"+dd+" − 1. Certainly not prime.";return;}if(p<8){out.textContent=nm+" is too small for a receipt; choose a larger exponent.";return;}
  if(p>23209){out.textContent=nm+": this page stops at p = 23,209, where the test takes a few seconds. Our runs outside the page went further; the results are in the table below.";return;}out.textContent="Turning…";setTimeout(()=>{out.innerHTML=rcLine(p,nm);},30);return;}
 if(S.ui==="ch"){out.textContent="Searching for a chain of wheels…";''')
rep('''   if(r==="ch"){''','''   if(r==="rc"){const k=Q.ran&&T>=8?rcShowK(T):0,hs=k?rcHalves(T-2,k):[];v=` Wheel ${f(T)}: ${Q.why}.`+(k?` With a receipt of ${k} numbers a checker turns ${f(hs[k-1])} times and makes ${2*k} small powers, instead of ${f(T-2)} turns.`:"")+(Q.ok?` <span class="g">2^${f(T)} − 1 is prime${Q.ran?", and this is a proof (Lucas–Lehmer)":""}.</span>`:` 2^${f(T)} − 1 is not prime.`);}
   else if(r==="ch"){''')
rep(' ch:"Machines 14, 15 and 16 in one,',' rc:"A different way to win: not a faster test, but a test that does not have to be done twice. Wheel p decides whether 2^p − 1 is prime. It is the two-cell wheel of machine 11 with step 3, squared p − 2 times; the first cell reads 0 exactly when 2^p − 1 is prime. That is the Lucas–Lehmer test, so the verdict is a proof. For the largest numbers one such test takes days, and a result is trusted only after a second run. The receipt replaces the second run. Think of the turns as a strip. The tester hands over the cells at the middle of the strip. If the first half and the second half are both right, the whole is right; and the two halves can be mixed into one claim about a strip of half the length, with a mixing number that the tester cannot choose (it is made from the cells themselves). Fold again and again, and what is left is a short strip that the checker turns for itself. The picture shows the folds for the wheel that decides now. Type 2^9689-1 in the box under Machine: the page tests it, writes the receipt and checks it, with the times. What a receipt proves, and what not: every changed number and every slip during the test was caught in our runs, but a tester who knows the true result can hand in a different one that the check accepts. That is known, and it is in the results below. The halving idea is Pietrzak’s (2018); the search for Mersenne primes uses it on a one-cell test.",\n ch:"Machines 14, 15 and 16 in one,')
open('prime3.html','w',encoding='utf-8').write(s); print('patched',len(s))

# afterwards, by hand in prime3.html: pasParse accepts 2^p - 1 up to p = 44,497 on machine 18; receipt wording for one number and for small p
# and: on machine 18 a mistake is a lamp that differs from the list of known Mersenne exponents
# header sentence: 'and machine 17 makes a chain of such wheels that proves a number of 100 digits in about a second:' -> 'machine 17 makes a chain of such wheels that proves a number of 100 digits in about a second, and machine 18 writes a receipt, so that a test of 2^p − 1 can be checked without doing it again:'
