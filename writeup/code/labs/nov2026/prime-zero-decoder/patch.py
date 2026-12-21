import sys
f=sys.argv[1]
t=open(f,encoding='utf-8').read()
def rep(a,b):
    global t
    assert t.count(a)==1,(t.count(a),a[:60])
    t=t.replace(a,b)

rep(""".node.lap2 .body { opacity:.5; }
""",""".node.lap2 .body { opacity:.5; }
.psi-ring { pointer-events:none; }
.psi-ring path, .psi-ring circle { fill:none; vector-effect:non-scaling-stroke; stroke-linejoin:round; }
.psi-base { stroke:#40536d; stroke-width:1; stroke-dasharray:2 4; }
.psi-true { stroke:#60a5fa; stroke-width:1.7; }
.psi-formula { stroke:#fb923c; stroke-width:1.7; }
.psi-res { stroke:#9ca3af; stroke-width:1.1; }
.key-psi { color:#60a5fa; } .key-formula { color:#fb923c; } .key-res { color:#9ca3af; }
""")

rep("""      <div class="panel group">
        <h3>What counts as a hit</h3>""","""      <div class="panel group">
        <h3>Riemann’s explicit formula</h3>
        <label class="inline"><input id="psiRing" type="checkbox" checked autocomplete="off"> <span>Draw ψ(x) − x inside the circle</span></label>
        <div class="ctl" style="margin-top:8px"><label for="zeros">Zeros of ζ in the sum: <strong id="zerosLabel">200</strong></label><input id="zeros" type="range" min="0" max="1000" step="1" value="575" autocomplete="off"></div>
        <p class="win-hint">ψ(x) = Σ ln p over the prime powers pᵏ ≤ x equals x − Σ<sub>ρ</sub> x<sup>ρ</sup>/ρ − ln 2π − ½ ln(1 − x⁻²), summed over the zeros ρ = ½ + iγ of the zeta function. <span class="key-psi">Blue</span>: ψ from the primes. <span class="key-formula">Orange</span>: the formula with the zeros you choose. <span class="key-res">Grey</span>: the residual, ×4. Outward is above x, inward below. The zeros beyond the first thirty are computed here with the Riemann–Siegel formula.</p>
        <p class="win-hint" id="psiInfo"></p>
      </div>
      <div class="panel group">
        <h3>What counts as a hit</h3>""")

rep("""        <span class="pill">Click a number to inspect it</span>
""","""        <span class="pill">Click a number to inspect it</span>
        <span class="pill psi-pill" hidden><span class="key-psi">━</span> ψ(x) − x from the primes</span>
        <span class="pill psi-pill" hidden><span class="key-formula">━</span> Explicit formula with the chosen zeros</span>
        <span class="pill psi-pill" hidden><span class="key-res">━</span> Residual ×4</span>
""")

rep("""["Self-number step","p + digit sum of p","self-step",""]
""","""["Self-number step","p + digit sum of p","self-step",""],
["Riemann’s explicit formula: next jump","next n > p where the formula with the chosen zeros rises by more than ¾ ln n between n − ½ and n + ½","riemann-next",""]
""")

rep("""function transform(p,code,k,N,S,C){""","""const Z30=[14.134725142,21.022039639,25.010857580,30.424876126,32.935061588,37.586178159,40.918719012,43.327073281,48.005150881,49.773832478,52.970321478,56.446247697,59.347044003,60.831778525,65.112544048,67.079810529,69.546401711,72.067157674,75.704690699,77.144840069,79.337375020,82.910380854,84.735492981,87.425274613,88.809111208,92.491899271,94.651344041,95.870634228,98.831194218,101.317851006];
const ZMAX=10000,zeta={g:Z30.slice(),t:Z30[29]+0.3,prev:null,done:false};
function thetaRS(t){return t/2*Math.log(t/(2*Math.PI))-t/2-Math.PI/8+1/(48*t)+7/(5760*t*t*t);}
function Zt(t){const a=Math.sqrt(t/(2*Math.PI)),m=Math.floor(a),th=thetaRS(t);let s=0;for(let n=1;n<=m;n++)s+=Math.cos(th-t*Math.log(n))/Math.sqrt(n);const p=a-m,c0=Math.cos(2*Math.PI*(p*p-p-1/16))/Math.cos(2*Math.PI*p);return 2*s+(m%2?1:-1)*Math.pow(a,-0.5)*c0;}
function zetaZeros(K){
 const z=zeta;if(z.prev===null)z.prev=Zt(z.t);
 while(z.g.length<K&&!z.done){
   const u=z.t+(z.t<600?0.02:0.04),v=Zt(u);
   if(z.prev*v<0){let a=z.t,b=u,fa=z.prev;for(let i=0;i<34;i++){const m=(a+b)/2,fm=Zt(m);if(fa*fm<=0)b=m;else{a=m;fa=fm;}}z.g.push((a+b)/2);}
   z.t=u;z.prev=v;if(u>10500)z.done=true;
 }
 return z.g;
}
function zeroCount(){const s=Number($("zeros").value);if(s<=0)return 0;const K=Math.min(ZMAX,Math.round(Math.pow(10,s/250)));return Math.min(K,zetaZeros(K).length);}
function explicitPsi(x,K){const G=zetaZeros(K),u=Math.log(x);let acc=0;for(let i=0;i<K;i++){const g=G[i];acc+=(0.5*Math.cos(g*u)+g*Math.sin(g*u))/(0.25+g*g);}return x-Math.log(2*Math.PI)-0.5*Math.log(1-1/(x*x))-2*Math.sqrt(x)*acc;}
const halfCache={K:-1,m:new Map()};
function explicitHalf(n,K){if(halfCache.K!==K||halfCache.m.size>300000){halfCache.K=K;halfCache.m=new Map();}let v=halfCache.m.get(n);if(v===undefined){v=explicitPsi(n+0.5,K);halfCache.m.set(n,v);}return v;}
function riemannNext(p,K){for(let n=Math.max(2,p+1);n<=p+400;n++){if(explicitHalf(n,K)-explicitHalf(n-1,K)>0.75*Math.log(n))return n;}return null;}
let sieveCache=null;
function primeSieve(L){if(sieveCache&&sieveCache.L>=L)return sieveCache.sv;const sv=new Uint8Array(L+1);sv[0]=1;if(L>=1)sv[1]=1;for(let i=2;i*i<=L;i++)if(!sv[i])for(let j=i*i;j<=L;j+=i)sv[j]=1;sieveCache={L,sv};return sv;}
function psiData(S,E){
 const sv=primeSieve(E),lam=new Float64Array(E-S+1);let base=0;
 for(let p=2;p<=E;p++){if(sv[p])continue;const lp=Math.log(p);for(let q=p;q<=E;q*=p){if(q<S)base+=lp;else lam[q-S]=lp;}}
 return {base,lam};
}
const PSI_LIMIT=5000000;
function drawPsiRing(S,E,W,cx,cy,r,nodeR){
 const on=$("psiRing").checked,info=$("psiInfo");
 document.querySelectorAll(".psi-pill").forEach(x=>x.hidden=!on);
 if(!on){info.textContent="";return null;}
 if(E>PSI_LIMIT){info.textContent="The ring is drawn for circles that end at or below "+PSI_LIMIT.toLocaleString("en-US")+".";document.querySelectorAll(".psi-pill").forEach(x=>x.hidden=true);return null;}
 const K=zeroCount(),G=zetaZeros(K),{base,lam}=psiData(S,E);
 const x0=Math.max(S-0.5,1.5),x1=E+0.5;
 const m=Math.max(600,Math.min(2400,Math.max(720,4*W),K?Math.floor(24e6/K):2400));
 let psi=base,nx=S;for(;nx<=x0;nx++)psi+=lam[nx-S];
 const blue=[],orange=[],res=[];let A=1,sumRes=0;
 for(let i=0;i<=m;i++){
   const x=x0+(x1-x0)*i/m;
   for(;nx<=x&&nx<=E;nx++){const l=lam[nx-S];if(l>0){blue.push([nx,psi-nx]);psi+=l;blue.push([nx,psi-nx]);A=Math.max(A,Math.abs(psi-nx),Math.abs(psi-l-nx));}}
   const b=psi-x,o=explicitPsi(x,K)-x;blue.push([x,b]);orange.push([x,o]);res.push([x,4*(b-o)]);A=Math.max(A,Math.abs(b));sumRes+=Math.abs(b-o);
 }
 const amp=14,rb=r-nodeR-8-1.5*amp,rr=rb-1.5*amp-8-amp;
 const pathOf=(pts,r0,clip)=>pts.map(([x,v],i)=>{const a=-Math.PI/2+2*Math.PI*(x-S)/W,R=r0+amp*Math.max(-clip,Math.min(clip,v/A));return (i?"L":"M")+(cx+R*Math.cos(a)).toFixed(2)+" "+(cy+R*Math.sin(a)).toFixed(2);}).join("");
 const g=el("g",{class:"psi-ring"});
 g.appendChild(el("circle",{class:"psi-base",cx,cy,r:rb}));g.appendChild(el("circle",{class:"psi-base",cx,cy,r:rr}));
 g.appendChild(el("path",{class:"psi-res",d:pathOf(res,rr,1)}));
 g.appendChild(el("path",{class:"psi-true",d:pathOf(blue,rb,1.5)}));
 g.appendChild(el("path",{class:"psi-formula",d:pathOf(orange,rb,1.5)}));
 const wave=K?2*Math.PI*E/G[K-1]:null;
 info.textContent=(K?`${K} zero${K===1?"":"s"}, up to γ = ${G[K-1].toFixed(2)}. The shortest wave in the sum near ${E} is 2πx/γ ≈ ${wave.toFixed(wave<10?2:0)}; each prime shows as its own step once this is well below the gaps.`:"No zeros: only x − ln 2π − ½ ln(1 − x⁻²).")+` Mean |residual| on this circle: ${(sumRes/(m+1)).toFixed(2)}. Ring scale: ±${A.toFixed(1)}.`;
 return g;
}
function transform(p,code,k,N,S,C){""")

rep(""" case "self-step": y=p+digitSum(p);break;
""",""" case "self-step": y=p+digitSum(p);break;
 case "riemann-next": y=riemannNext(p,zeroCount());break;
""")

rep(""" state.edges.forEach(e=>{if(e.label)svg.appendChild(e.label);});
""",""" state.edges.forEach(e=>{if(e.label)svg.appendChild(e.label);});
 {const ring=drawPsiRing(S,E,W,cx,cy,r,nodeR);if(ring)svg.appendChild(ring);}
""")

rep("""$("doubleWheel").addEventListener("change",render);
""","""$("doubleWheel").addEventListener("change",render);
$("psiRing").addEventListener("change",render);
$("zeros").addEventListener("input",()=>{$("zerosLabel").textContent=zeroCount();if($("psiRing").checked||$("experiment").value==="riemann-next")render();});
""")
open(f,'w',encoding='utf-8').write(t)
