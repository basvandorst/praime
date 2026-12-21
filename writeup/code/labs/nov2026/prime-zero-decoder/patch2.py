import sys
f=sys.argv[1]
t=open(f,encoding='utf-8').read()
def rep(a,b):
    global t
    assert t.count(a)==1,(t.count(a),a[:60])
    t=t.replace(a,b)
rep("""    <div id="atlasStatus" class="note" hidden></div>""","""    <div id="atlasFilters" hidden style="margin-top:8px"><label class="inline"><input id="atlasHideZero" type="checkbox" checked autocomplete="off"> <span>Hide transformations that cannot reach a prime (sieve score below 0.1)</span></label><label class="inline"><input id="atlasHideNext" type="checkbox" checked autocomplete="off"> <span>Hide transformations that look up the next prime</span></label><p class="note" id="atlasHidden" style="margin-top:4px"></p></div>
    <div id="atlasStatus" class="note" hidden></div>""")
rep("""function drawAtlas(rows,P){
""","""const USES_NEXT_PRIME=new Set(["prime-gap","gap-merit","capelle","gap-diff","run-mod4","neighbour-mean","riemann-next"]);
let atlasLast=null;
function drawAtlas(allRows,P){
 atlasLast={rows:allRows,P};
 const hideZero=$("atlasHideZero").checked,hideNext=$("atlasHideNext").checked;
 const isZero=r=>r.sieve===null||r.sieve<0.1,isNext=r=>USES_NEXT_PRIME.has(r.code);
 const rows=allRows.filter(r=>!(hideNext&&isNext(r))&&!(hideZero&&isZero(r)));
 const gone=allRows.filter(r=>!rows.includes(r)),names=l=>l.map(r=>r.nr+". "+r.name).join(", ");
 const goneNext=gone.filter(r=>hideNext&&isNext(r)),goneZero=gone.filter(r=>!goneNext.includes(r));
 $("atlasFilters").hidden=false;
 $("atlasHidden").textContent=`Showing ${rows.length} of ${allRows.length}.`+(goneNext.length?` Next prime (${goneNext.length}): ${names(goneNext)}.`:"")+(goneZero.length?` Cannot reach a prime (${goneZero.length}): ${names(goneZero)}.`:"");
""")
rep("""$("experiment").value=c.dataset.code;render();drawAtlas(rows,P);}));
 const tb""","""$("experiment").value=c.dataset.code;render();drawAtlas(allRows,P);}));
 const tb""")
rep("""$("experiment").value=tr.dataset.code;render();drawAtlas(rows,P);}));
}""","""$("experiment").value=tr.dataset.code;render();drawAtlas(allRows,P);}));
}
["atlasHideZero","atlasHideNext"].forEach(id=>$(id).addEventListener("change",()=>{if(atlasLast)drawAtlas(atlasLast.rows,atlasLast.P);}));""")
open(f,'w',encoding='utf-8').write(t)
open(f.replace("new_prime","t3"),'w',encoding='utf-8').write(t.replace("applyDefaults();\nrender();","applyDefaults();\nrender();computeAtlas();",1))
