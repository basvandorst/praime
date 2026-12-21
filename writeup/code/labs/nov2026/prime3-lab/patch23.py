s=open('prime3.html',encoding='utf-8').read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(a[:70],s.count(a))
    s=s.replace(a,b)
rep('<option value="rc">18. Two cells with a receipt (2^p − 1: a test that can be checked without doing it again)</option>','<option value="rc">18. Two cells with a receipt (2^p − 1: a test that can be checked without doing it again)</option>\n      <option value="n2">19. Two cells from a start of norm 2 (alone, and settled for every number below 2^64)</option>')
rep('ch:"ch",rc:"rc"}','ch:"ch",rc:"rc",n2:"n2"}')
rep('"ec","ch","rc"]','"ec","ch","rc","n2"]')
rep('||S.v==="ch"||S.v==="rc")','||S.v==="ch"||S.v==="rc"||S.v==="n2")',5)
rep('||S.ui==="ch"||S.ui==="rc")','||S.ui==="ch"||S.ui==="rc"||S.ui==="n2")',2)
rep('||r==="ch"||r==="rc"','||r==="ch"||r==="rc"||r==="n2"')
rep('case"ch":case"rc":return','case"ch":case"rc":case"n2":return')
js='''const N2C=new Map();
function n2Start(n){const r=chIsqrt(n);if(r*r===n)return{sq:true};for(let a=1n;a<=100000n;a++){for(const c of(a>=2n?[a*a-2n,a*a+2n]:[a*a+2n])){const j=chJac(c,n);if(j===-1)return{a,c};if(j===0&&c%n!==0n)return{f:c};}}return{sq:true};}
function n2Test(n){const Z={r:2,c:0,a:0,cells:[],ok:false,qs:[]};if(n===2n)return{...Z,ok:true,msg:"2 is the only even prime: let through by hand"};if(n%2n===0n)return{...Z,msg:"even: turned away"};
 const s=n2Start(n);if(s.sq)return{...Z,msg:"a square has no step: turned away"};if(s.f)return{...Z,msg:"shares a factor with "+s.f+": turned away"};
 const h=duoPow(s.a,s.c,n,n),want=[s.a%n,n-1n];return{r:2,c:Number(s.c),a:Number(s.a),cells:h,want,ok:h[0]===want[0]&&h[1]===want[1],qs:[],msg:""};}
'''
rep('const ECC=new Map();',js+'const ECC=new Map();')
rep('function oneOk(k){if(S.v==="rc")return rcOne(k);','function oneOk(k){if(S.v==="n2"){let v=N2C.get(k);if(v===undefined){v=n2Test(BigInt(k));N2C.set(k,v);}return v;}if(S.v==="rc")return rcOne(k);')
i=s.index('function pasTri(T,r,c,Q3){'); j=s.index('function draw(){')
seg=s[i:j]; k=seg.count('S.v==="np"'); assert k>=3,k
seg=seg.replace('S.v==="np"','(S.v==="np"||S.v==="n2")')
s=s[:i]+seg+s[j:]
rep(' if(S.ui==="rc"){const N1=n+1n;',''' if(S.ui==="n2"){out.textContent="Turning…";setTimeout(()=>{const t0=performance.now(),Q=n2Test(n),tm=Math.max(1,Math.round(performance.now()-t0)).toLocaleString("en-US")+" ms",small=n<18446744073709551616n;
   if(!Q.cells.length)out.innerHTML=Q.ok?`<span style="color:var(--green);font-weight:600">${name}: ${Q.msg}.</span>`:name+": "+Q.msg+". Certainly not prime.";
   else if(Q.ok)out.innerHTML=`<span style="color:var(--green);font-weight:600">${name}: two cells with step ${Q.c.toLocaleString("en-US")}, started at ${Q.a} and 1, read ${Q.a} and −1 after n turns: home (${tm}). ${small?"Prime. Below 2^64 this wheel is settled: a number that fools it must fool the doubling wheel, all such numbers are listed, and none of them came home.":"Probably prime. Above 2^64 no mistake of this wheel is known, but nothing is proved there."}</span>`;
   else out.textContent=`${name}: two cells with step ${Q.c.toLocaleString("en-US")}, started at ${Q.a} and 1, do not read ${Q.a} and −1 after n turns (${tm}). Certainly not prime.`;},30);return;}
 if(S.ui==="rc"){const N1=n+1n;''')
rep('''   if(r==="rc"){''','''   if(r==="n2")v=!Q.cells.length?` Wheel ${f(T)}: ${Q.msg}.`:Q.ok?` Wheel ${f(T)} has two cells with step ${f(Q.c)}; they start at ${Q.a} and 1, and ${Q.a} × ${Q.a} − ${f(Q.c)} = ${Q.a*Q.a-Q.c}. After ${f(T)} turns they read ${Q.a} and −1. <span class="g">Home: ${f(T)} is prime.</span> A number that is not prime and came home here would also fool the doubling wheel, and every such number below 2^64 was tried.`:` Wheel ${f(T)} has two cells with step ${f(Q.c)}; they start at ${Q.a} and 1. After ${f(T)} turns they read ${f(Number(Q.cells[0]))} and ${f(Number(Q.cells[1]))}, not ${Q.a} and −1: ${f(T)} is not prime.`;
   else if(r==="rc"){''')
rep(' rc:"A different way to win:',' n2:"Machine 11 with a better start. The two cells of wheel n start at a and 1 instead of 1 and 1, where a × a is 2 more or 2 less than the step c. The machine takes the first a = 1, 2, 3, … for which a × a − 2 or a × a + 2 is a step that n does not fit. Every prime comes home with the cells reading a and −1; that is proved. Now the point of the 2. Multiply the two cells of the start in the way that makes them one number, a × a − c: it is 2 or −2. This number is doubled at every turn, like the doubling wheel of machine 7. So a number that is not prime and still came home would fool the doubling wheel too. All 118,968,378 numbers below 2^64 that fool the doubling wheel are known, and we put every one on this wheel: none came home. So for every number below 2^64 this one wheel, alone, never errs. That is as far as a list can take it; above 2^64 no mistake is known and nothing is proved. On machine 11 the same argument needs the doubling wheel as a second test, except when the step is 3. The price: one powering of two cells, about the work of two doubling wheels. Mathematicians know the wheel as a Frobenius test for x² − 2ax ± 2.",\n rc:"A different way to win:')
open('prime3.html','w',encoding='utf-8').write(s); print('patched',len(s),'np spots',k)

# header sentence: 'and machine 18 writes a receipt, so that a test of 2^p − 1 can be checked without doing it again:' -> 'machine 18 writes a receipt, so that a test of 2^p − 1 can be checked without doing it again, and machine 19 is one small wheel that is settled for every number below 2^64:'
# afterwards, by hand in prime3.html and chain.js: the chain search starts only when machine 19's wheel is home (a composite that fools the doubling wheel is turned away at once)
