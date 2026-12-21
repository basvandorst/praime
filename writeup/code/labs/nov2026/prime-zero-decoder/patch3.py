import sys
f=sys.argv[1]
t=open(f,encoding='utf-8').read()
def rep(a,b):
    global t
    assert t.count(a)==1,(t.count(a),a[:60])
    t=t.replace(a,b)
rep(""".psi-res { stroke:#9ca3af; stroke-width:1.1; }""",""".psi-res { stroke:#9ca3af; stroke-width:1.1; }
.psi-point { stroke:#2dd4bf; stroke-width:1.3; }
.key-point { color:#2dd4bf; }""")
rep("""        <p class="win-hint" id="psiInfo"></p>""","""        <p class="win-hint"><span class="key-point">Green spikes</span>: the pointwise detector. Primes above 2 sit on odd numbers, two apart, so the staircase is not needed, only its value at each odd n: Λ̂(n) = 2 − (4/√n) · Σ cos(γ ln n) over the zeros with γ ≤ πn/2. It comes out near ln n at a prime and near 0 at a composite. Spike height is Λ̂(n)/ln n; the dashed line is 1. With fewer zeros than πn/2 needs, the sum stops at the last chosen zero.</p>
        <p class="win-hint" id="psiInfo"></p>""")
rep("""        <span class="pill psi-pill" hidden><span class="key-res">━</span> Residual ×4</span>
""","""        <span class="pill psi-pill" hidden><span class="key-res">━</span> Residual ×4</span>
        <span class="pill psi-pill" hidden><span class="key-point">━</span> Pointwise detector Λ̂(n)/ln n at odd n</span>
""")
rep("""["Riemann’s explicit formula: next jump","next n > p where the formula with the chosen zeros rises by more than ¾ ln n between n − ½ and n + ½","riemann-next",""]
""","""["Riemann’s explicit formula: next jump","next n > p where the formula with the chosen zeros rises by more than ¾ ln n between n − ½ and n + ½","riemann-next",""],
["Riemann pointwise: next odd spike","next odd n > p where Λ̂(n) = 2 − (4/√n) · Σ cos(γ ln n), over the chosen zeros with γ ≤ πn/2, is above ¾ ln n","riemann-point",""]
""")
rep("""let sieveCache=null;""","""const pointCache={K:-1,m:new Map()};
function lambdaHat(n,K){
 if(pointCache.K!==K||pointCache.m.size>300000){pointCache.K=K;pointCache.m=new Map();}
 let v=pointCache.m.get(n);if(v!==undefined)return v;
 const G=zetaZeros(K),L=Math.log(n),rn=Math.sqrt(n),cap=Math.PI*n/2;let s=0,i=0;
 for(;i<K&&G[i]<=cap;i++)s+=Math.cos(G[i]*L);
 const T=i<K?cap:(K?G[K-1]:0);
 v=T>0?Math.PI*rn*(rn-2*s)/T:0;
 pointCache.m.set(n,v);return v;
}
function riemannPoint(p,K){if(p<2)return 2;for(let n=p+1+(p%2);n<=p+400;n+=2){if(lambdaHat(n,K)>0.75*Math.log(n))return n;}return null;}
let sieveCache=null;""")
rep(""" const wave=K?""",""" const rp=rr-amp-8-30,hp=26;let spikes="";
 for(let n=Math.max(3,S+1-(S%2));n<=E;n+=2){const q=Math.max(-0.3,Math.min(1.3,lambdaHat(n,K)/Math.log(n))),a=-Math.PI/2+2*Math.PI*(n-S)/W,c=Math.cos(a),si=Math.sin(a);spikes+=`M${(cx+rp*c).toFixed(2)} ${(cy+rp*si).toFixed(2)}L${(cx+(rp+hp*q)*c).toFixed(2)} ${(cy+(rp+hp*q)*si).toFixed(2)}`;}
 g.appendChild(el("circle",{class:"psi-base",cx,cy,r:rp}));g.appendChild(el("circle",{class:"psi-base",cx,cy,r:rp+hp}));
 if(spikes)g.appendChild(el("path",{class:"psi-point",d:spikes}));
 const wave=K?""")
rep("""+` Mean |residual| on this circle:""","""+(K?` The pointwise detector needs γ ≤ π·${E}/2 ≈ ${(Math.PI*E/2).toFixed(0)} at ${E}; these zeros cover it up to n ≈ ${Math.floor(2*G[K-1]/Math.PI)}.`:"")+` Mean |residual| on this circle:""")
rep(""" case "riemann-next": y=riemannNext(p,zeroCount());break;
""",""" case "riemann-next": y=riemannNext(p,zeroCount());break;
 case "riemann-point": y=riemannPoint(p,zeroCount());break;
""")
rep("""$("experiment").value==="riemann-next")render();""","""$("experiment").value.startsWith("riemann-"))render();""")
rep(""""neighbour-mean","riemann-next"]""",""""neighbour-mean","riemann-next","riemann-point"]""")
open(f,'w',encoding='utf-8').write(t)
b=f.rsplit("/",1)[0]+"/"
open(b+"t4.html",'w',encoding='utf-8').write(t.replace('$("experiment").value="fib-mod";$("lineFilter")','$("experiment").value="riemann-point";$("zeros").value="750";$("zerosLabel").textContent=zeroCount();$("limit").value=300;$("limitNum").value=300;$("lineFilter")',1).replace('$("experiment").value!=="fib-mod"','false'))
