import sys
f=sys.argv[1]
s=open(f,encoding='utf-8').read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:70])
    s=s.replace(a,b)
a='<div class="ctl wide"><span class="lab">Speed: '
rep(a,'<div class="ctl wide"><label for="own">Gears of your own (machines 1 to 4 and 6 to 8; empty = all gears 1 to N)</label><input id="own" type="text" placeholder="for example 29, 31" autocomplete="off" spellcheck="false" aria-label="Gears of your own" style="width:100%;box-sizing:border-box;background:#0e1828;color:#edf4ff;border:1px solid #40536d;border-radius:7px;padding:6px 8px;font:inherit"></div>\n    '+a)
rep('function gears(){if(S.ui==="primew")','function ownOn(){return !!S.own&&S.own.length>0&&!fitMode()&&!HITOFF.has(rule())&&rule()!=="pattern";}\nfunction setOwn(t){S.own=[...new Set((String(t).match(/\\d+/g)||[]).map(Number).filter(k=>k>=1&&k<=NX))].sort((x,y)=>x-y).slice(0,250);}\nfunction gears(){if(ownOn())return S.own.slice();if(S.ui==="primew")')
rep('function hitNote(t,l){const F=nFac(),H=S.hit||(S.hit={});for(const p of F.ps)if(H[p]===undefined&&l.includes(p))H[p]=t;if(H.all===undefined&&l.includes(F.N)&&F.ps.every(p=>l.includes(p)))H.all=t;}',
    'function hitSet(){return ownOn()?{own:true,ps:S.own,N:0}:nFac();}\nfunction hitNote(t,l){const F=hitSet(),H=S.hit||(S.hit={});for(const p of F.ps)if(H[p]===undefined&&l.includes(p))H[p]=t;if(H.all===undefined&&(F.own||l.includes(F.N))&&F.ps.every(p=>l.includes(p)))H.all=t;}')
rep('const f=x=>x.toLocaleString("en-US"),F=nFac(),H=S.hit||(S.hit={}),G=S.L.G,div=r==="div",hm=homeNums(T),many=F.ps.length>1;','const f=x=>x.toLocaleString("en-US"),F=hitSet(),H=S.hit||(S.hit={}),G=S.L.G,div=r==="div",hm=homeNums(T),many=F.ps.length>1;')
rep(' const all=F.prime?`<p class="hist">No smaller gear divides it',''' if(F.own){const gc=(a,b)=>b?gc(b,a%b):a;let L=1;for(const k of F.ps){L=L/gc(L,k)*k;if(L>9e15){L=0;break;}}
  const rows=F.ps.slice(0,12).map(row).join("")+(F.ps.length>12?`<p class="hist">and ${F.ps.length-12} more gears</p>`:""),tog=many?`<p>${H.all!==undefined?`<span class="g">All home together</span> first at tick <b>${f(H.all)}</b>`:`All home together: not yet${div&&L?`, due at tick <b>${f(L)}</b>`:""}`}</p>`:"";
  return `<div class="res"><h3>Your gears: ${F.ps.slice(0,12).map(f).join(", ")}${F.ps.length>12?", …":""}</h3>${rows}${tog}<p class="hist">Only these gears turn. Empty the field to get the gears 1 to ${f(S.N)} back.</p></div>`;}
 const all=F.prime?`<p class="hist">No smaller gear divides it''')
rep('$("countNum").addEventListener("change",e=>{setN(Number(e.target.value));fresh();});','$("countNum").addEventListener("change",e=>{setN(Number(e.target.value));fresh();});\n$("own").addEventListener("change",e=>{setOwn(e.target.value);fresh();});')
rep('const nn=Number(q.get("n"));if(nn>=2&&nn<=NX)setN(nn);','const nn=Number(q.get("n"));if(nn>=2&&nn<=NX)setN(nn);const og=q.get("g");if(og){$("own").value=og;setOwn(og);}')
rep(' const head=F.prime?`${f(F.N)} is prime`',' const head=F.own?"":F.prime?`${f(F.N)} is prime`')
open(f,'w',encoding='utf-8').write(s)
