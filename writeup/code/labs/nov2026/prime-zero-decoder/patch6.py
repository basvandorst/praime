import sys
f=sys.argv[1]
t=open(f,encoding='utf-8').read()
def rep(a,b):
    global t
    assert t.count(a)==1,(t.count(a),a[:60])
    t=t.replace(a,b)
rep("""        <p class="win-hint" id="psiInfo"></p>""","""        <p class="win-hint" id="psiInfo"></p>
        <button id="cmpBtn" type="button">Compare the four detectors on this circle</button>
        <div id="cmpOut" class="win-hint" style="margin-top:8px"></div>""")
rep("""$("psiRing").addEventListener("change",render);""","""$("psiRing").addEventListener("change",render);
function compareDetectors(){
 const C=Number($("limit").value),S=readStart(),N=S+C-1,K=zeroCount(),ps=primesInRange(S,N),G=zetaZeros(K);
 const rows=[["125 step","2πn (about)",p=>riemannNext(p,K)],["126 odd spikes","0.5·πn",p=>riemannPoint(p,K)],["127 on 6k ± 1","0.333·πn",p=>riemannWheel6(p,K)],["128 decoder","0.2·πn",p=>riemannDecode(p,S,K)]];
 const out=rows.map(([name,need,f])=>{let ok=0;for(const p of ps){if(f(p)===nextPrime(p))ok++;}return `<tr><td>${name}</td><td>${need}</td><td class="${ok===ps.length?"yes":"no"}">${ok} of ${ps.length}</td></tr>`;}).join("");
 $("cmpOut").innerHTML=ps.length?`<table style="width:100%;border-collapse:collapse"><thead><tr><th style="text-align:left">Detector</th><th style="text-align:left">Zeros it needs up to</th><th style="text-align:left">Next prime right</th></tr></thead><tbody>${out}</tbody></table>${K} zeros${K?", up to γ = "+G[K-1].toFixed(0)+" = "+(G[K-1]/(Math.PI*N)).toFixed(3)+"·πn at n = "+N:""}.`:"No primes on this circle.";
}
$("cmpBtn").addEventListener("click",compareDetectors);""")
rep(""".key-point { color:#2dd4bf; }""",""".key-point { color:#2dd4bf; }
#cmpOut td, #cmpOut th { padding:2px 4px 2px 0; }
#cmpOut .yes { color:#4ade80; font-weight:600; }""")
open(f,'w',encoding='utf-8').write(t)
b=f.rsplit("/",1)[0]+"/"
open(b+"t7.html",'w',encoding='utf-8').write(t.replace("applyDefaults();\nrender();",'applyDefaults();$("start").value=5000;$("limit").value=600;$("limitNum").value=600;$("zeros").value="880";$("zerosLabel").textContent=zeroCount();\nrender();compareDetectors();',1).replace('$("experiment").value!=="fib-mod"','false'))
