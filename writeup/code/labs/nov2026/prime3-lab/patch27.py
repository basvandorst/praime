s=open('prime3.html',encoding='utf-8').read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(a[:70],s.count(a))
    s=s.replace(a,b)
rep('S.ui==="rc"||S.ui==="n2"||S.ui==="sq"||S.ui==="cnt")?"":"none";pasLab();','S.ui==="rc"||S.ui==="n2"||S.ui==="sq"||S.ui==="cnt"||S.ui==="inh")?"":"none";pasLab();',2)
rep('''function pasLab(){const c=S.ui==="cnt";document.querySelector('label[for="pasN"]').textContent=c?"Count the primes up to a number of your own (try 10^9)":"Test a number of your own on this wheel";$("pasGo").textContent=c?"Count":"Test";}''',
    '''function pasLab(){const c=S.ui==="cnt",h=S.ui==="inh";document.querySelector('label[for="pasN"]').textContent=c?"Count the primes up to a number of your own (try 10^9)":h?"Prove a number of your own with helpers (try 2223990533)":"Test a number of your own on this wheel";$("pasGo").textContent=c?"Count":h?"Prove":"Test";}''')
js='''const INB={F:new Map(),M:new Map(),R:new Map(),steps:0,part:false};
function inFac(N){let v=INB.F.get(N);if(v)return v;v=[];for(const[sd,m]of[[0,N-1n],[1,N+1n]]){const T=chTrial(m);for(const[p,e]of T.fs)v.push([p**BigInt(e),p,sd]);const st=T.cof>1n?[T.cof]:[];while(st.length){const c=st.pop();if(chSprp(c)){const i=v.findIndex(x=>x[1]===c&&x[2]===sd);if(i>=0)v[i][0]*=c;else v.push([c,c,sd]);}else{const d=chRho(c,300000);if(d!==null){st.push(d);st.push(c/d);}else INB.part=true;}}}
 v.sort((a,b)=>a[0]<b[0]?1:a[0]>b[0]?-1:0);INB.F.set(N,v);return v;}
function inAt(N,g){if(N===2n)return true;if(g<=0)return false;if(g===1){const a=(N-1n)&-(N-1n),b=(N+1n)&-(N+1n),L=a>b?a:b;return L*L>N;}const key=N+"|"+g;let v=INB.M.get(key);
 if(v===undefined){if(++INB.steps>6000)throw new Error("long");let F1=1n,F2=1n,L=1n;v=false;for(const[pe,p,sd]of inFac(N)){if(!inAt(p,g-1))continue;const G1=sd?F1:F1*pe,G2=sd?F2*pe:F2,M=G1*G2/chGcd(G1,G2);if(M===L)continue;F1=G1;F2=G2;L=M;if(L*L>N){v=true;break;}}INB.M.set(key,v);}return v;}
function inRounds(N){let r=INB.R.get(N);if(r===undefined){if(N===2n)r=0;else{r=1;while(!inAt(N,r)){r++;if(r>40)throw new Error("deep");}}INB.R.set(N,r);}return r;}
function inX(F1,F2){const g=chGcd(F1,F2),m=F2/g;if(m===1n)return 1n;return 1n+F1*((((-2n/g)%m+m)%m)*chInv((F1/g)%m,m)%m);}
function inNode(N){const r=inRounds(N);let F1=1n,F2=1n,L=1n;const Q1=[],Q2=[],hs=[];
 if(r===1){const a=(N-1n)&-(N-1n),b=(N+1n)&-(N+1n);if(a>b){F1=a;Q1.push(2n);}else{F2=b;Q2.push(2n);}L=a>b?a:b;}
 else for(const[pe,p,sd]of inFac(N)){if(!inAt(p,r-1))continue;const G1=sd?F1:F1*pe,G2=sd?F2*pe:F2,M=G1*G2/chGcd(G1,G2);if(M===L)continue;F1=G1;F2=G2;L=M;(sd?Q2:Q1).push(p);if(!hs.includes(p))hs.push(p);if(L*L>N)break;}
 let ok=true,bad=false;try{if(Q1.length&&!chMinus(N,Q1))ok=false;if(ok&&Q2.length&&!chPlus(N,Q2))ok=false;}catch(e){ok=false;bad=true;}if(ok){const x=inX(F1,F2);if(x>1n&&x<N&&N%x===0n){ok=false;bad=true;}}return{N,r,F1,F2,L,Q1,Q2,hs,ok,bad};}
function inLine(n,name){const G=t=>`<span style="color:var(--green);font-weight:600">${t}</span>`,t0=performance.now(),ms=()=>Math.max(1,Math.round(performance.now()-t0)).toLocaleString("en-US")+" ms";if(n===2n)return G("2 is the wheel that is lit from the start.");
 if(!chSprp(n))return`${name} does not come home on the doubling wheel (machine 7): certainly not prime.`;if(INB.F.size>20000){INB.F.clear();INB.M.clear();INB.R.clear();}INB.steps=0;INB.part=false;
 const seen=new Map(),order=[];let fail=null,why="";const walk=N=>{if(N===2n||seen.has(N))return true;const nd=inNode(N);seen.set(N,nd);order.push(nd);if(!nd.ok){fail=nd;return false;}for(const h of nd.hs)if(!walk(h))return false;return true;};
 let ok=false;try{ok=walk(n);}catch(e){why=e.message;}
 if(!ok){if(fail&&fail.N===n&&fail.bad)return`${name} fools the doubling wheel, but a check turn that every prime makes failed (${ms()}). Certainly not prime.`;return`${name} passes the doubling wheel, so it is probably prime, but the page could not finish a proof: `+(why?"it could not take the neighbours of the number, or of a helper, far enough apart":"a helper could not be proved")+` (${ms()}). Machine 17 has more ways to try.`;}
 order.sort((a,b)=>a.N<b.N?1:a.N>b.N?-1:0);const root=seen.get(n),sh=chShort,row=nd=>`${sh(nd.N)}, round ${nd.r}: `+[nd.F1>1n?`${sh(nd.F1)} out of n − 1 (lit wheel${nd.Q1.length>1?"s":""} ${nd.Q1.map(sh).join(", ")})`:"",nd.F2>1n?`${sh(nd.F2)} out of n + 1 (lit wheel${nd.Q2.length>1?"s":""} ${nd.Q2.map(sh).join(", ")})`:""].filter(x=>x).join(" and ")+".";
 return G(`${name} is prime, and this is a proof: ${INB.part?"proved in "+root.r+" rounds (the page could not take every neighbour apart, so fewer rounds may be enough)":"lit in round "+root.r}, with ${order.length-1} helper${order.length===2?"":"s"} between it and wheel 2 (${ms()}).`)+"<br>"+order.slice(0,12).map(row).join("<br>")+(order.length>12?`<br>… and ${order.length-12} smaller helpers, each proved the same way.`:"")+"<br>Each line: the part that lit wheels take out of n − 1 and n + 1; that part times itself is more than n.";}
'''
rep('const N2C=new Map();',js+'const N2C=new Map();')
rep(' if(S.ui==="n2"||S.ui==="sq"){out.textContent="Turning…";',''' if(S.ui==="inh"){if(d>30){out.textContent="On this machine the page takes numbers of at most 30 digits, because it has to take n − 1 and n + 1 apart.";return;}out.textContent="Asking the neighbours…";setTimeout(()=>{out.innerHTML=inLine(n,name);},30);return;}
 if(S.ui==="n2"||S.ui==="sq"){out.textContent="Turning…";''')
rep('The two proof steps are old (Pocklington 1914; Morrison, and Brillhart, Lehmer and Selfridge, 1975).','Type a number of up to 30 digits in the box under Machine to see its helpers, round by round, down to wheel 2; 76175908868713 shows seven rounds. The two proof steps are old (Pocklington 1914; Morrison, and Brillhart, Lehmer and Selfridge, 1975).')
open('prime3.html','w',encoding='utf-8').write(s); print('patched',len(s))
