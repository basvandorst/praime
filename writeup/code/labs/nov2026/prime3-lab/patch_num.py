import sys
f=sys.argv[1]
s=open(f,encoding='utf-8').read()
def rep(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:70])
    s=s.replace(a,b)
i=s.index('function nFac(){'); j=s.index('function showRec(T){')
new=r'''function nFac(){const N=S.num||S.N;if(S.nf&&S.nf.N===N)return S.nf;const ps=[],es=[];let m=N;for(let p=2;p*p<=m;p++)if(m%p===0){let e=0;while(m%p===0){m/=p;e++;}ps.push(p);es.push(e);}if(m>1){ps.push(m);es.push(1);}return S.nf={N,ps,es,prime:ps.length===1&&es[0]===1};}
function hitSet(){return ownOn()?{own:true,ps:S.own,N:0}:nFac();}
function hitNote(t,l){const F=hitSet(),H=S.hit||(S.hit={});for(const p of F.ps)if(H[p]===undefined&&l.includes(p))H[p]=t;if(H.all===undefined&&(F.own||l.includes(F.N))&&F.ps.every(p=>l.includes(p)))H.all=t;}
function hitBlk(T){const r=rule();if(fitMode()||HITOFF.has(r))return"";const f=x=>x.toLocaleString("en-US"),F=hitSet(),H=S.hit||(S.hit={}),G=S.L.G,div=r==="div",hm=homeNums(T),many=F.ps.length>1,gm=G[G.length-1],first=p=>div?(T>=p?p:undefined):H[p];
 const row=(p,n)=>{const co=n?` <span class="hist">(${f(n)} = ${f(p)} × ${f(n/p)})</span>`:"";if(!G.includes(p))return `<p>Gear ${f(p)}${co} is not in the machine${!F.own&&p<=nmax()?`: set “How many” to ${f(p)} or more`:""}</p>`;const t=first(p);return t!==undefined?`<p>Gear <span class="g">${f(p)}</span>${co} first home at tick <b>${f(t)}</b>${hm.includes(p)?", and home now":""}</p>`:`<p>Gear ${f(p)}${co}: not home yet${div?`, due at tick <b>${f(p)}</b>`:""}</p>`;};
 if(F.own){const gc=(a,b)=>b?gc(b,a%b):a;let L=1;for(const k of F.ps){L=L/gc(L,k)*k;if(L>9e15){L=0;break;}}const ta=div?(L&&T>=L?L:undefined):H.all;
  const rows=F.ps.slice(0,12).map(p=>row(p,0)).join("")+(F.ps.length>12?`<p class="hist">and ${F.ps.length-12} more gears</p>`:""),tog=many?`<p>${ta!==undefined?`<span class="g">All home together</span> first at tick <b>${f(ta)}</b>`:`All home together: not yet${div&&L?`, due at tick <b>${f(L)}</b>`:""}`}</p>`:"";
  const n=S.num,y=n?F.ps.filter(k=>n%k===0):[],no=n?F.ps.filter(k=>n%k!==0):[],nl=n&&div?`<p>Your number ${f(n)}: ${y.length?`<span class="g">divided by ${y.slice(0,12).map(k=>`${f(k)} (${f(k)} × ${f(n/k)})`).join(", ")}${y.length>12?", …":""}</span>`:"divided by none of these gears"}${no.length?`; not by ${no.slice(0,12).map(f).join(", ")}${no.length>12?", …":""}`:""}. At tick ${f(n)} exactly the gears that divide it are home.</p>`:"";
  return `<div class="res"><h3>Your gears: ${F.ps.slice(0,12).map(f).join(", ")}${F.ps.length>12?", …":""}</h3>${rows}${tog}${nl}<p class="hist">Only these gears turn. Empty the field to get the gears 1 to ${f(S.N)} back.</p></div>`;}
 const n=F.N,inG=G.includes(n),head=F.prime?`${f(n)} is prime`:`${f(n)} = ${F.ps.map((p,i)=>f(p)+(F.es[i]>1?`<sup>${F.es[i]}</sup>`:"")).join(" × ")}`;
 let dl="";if(div){const dv=G.filter(k=>n%k===0);dl=`<p>${T===n?"Now, at":"At"} tick <b>${f(n)}</b> the gears at home are the gears that divide it: <span class="g">${dv.slice(0,24).map(f).join(", ")}${dv.length>24?", …":""}</span>${n>gm?` (gears up to ${f(gm)})`:""}</p>`;}
 const ta=div?(inG&&T>=n?n:undefined):H.all,tog=F.prime||!inG?"":ta!==undefined?`Gear ${f(n)} and its prime gear${many?"s":""} were first home together at tick ${f(ta)}. `:`Gear ${f(n)} and its prime gear${many?"s":""} home together: not yet${div?`, due at tick ${f(n)}`:""}. `;
 const src=S.num?"The number comes from the field “Your number”.":"The number is the largest gear, set under “How many”; or type one under “Your number”.";
 return `<div class="res"><h3>Your number: ${head}</h3>${F.prime?(inG?row(n,0):""):F.ps.map(p=>row(p,n)).join("")}${dl}<p class="hist">${F.prime?"No gear between 1 and itself divides it. ":tog}${src}</p></div>`;}
function setNum(v){const n=Math.round(Number(v));S.num=n>=2&&n<=1e12?n:0;}
'''
s=s[:i]+new+s[j:]
a='<div class="ctl wide"><label for="own">'
rep(a,'<div class="ctl wide"><label for="num">Your number (which gears divide it?)</label><div class="row"><input id="num" type="number" min="2" max="1000000000000" step="1" inputmode="numeric" placeholder="for example 1234" autocomplete="off" aria-label="Your number" style="flex:1;min-width:0;background:#0e1828;color:#edf4ff;border:1px solid #40536d;border-radius:7px;padding:6px 8px;font:inherit"><button id="numGo" type="button">Go to its tick</button></div></div>\n    '+a)
rep('$("own").addEventListener("change",e=>{setOwn(e.target.value);fresh();});','$("own").addEventListener("change",e=>{setOwn(e.target.value);fresh();});\n$("num").addEventListener("change",e=>{setNum(e.target.value);fresh();});\n$("numGo").addEventListener("click",()=>{setNum($("num").value);if(!S.num)return;if(fitMode()||rule()!=="div"){$("variant").value="ratchet";setMachine("ratchet");setN(S.N);}if(!ownOn()&&S.num<=5000&&S.N<S.num)setN(S.num);fresh();if(S.num<=1e6){setRun(false);S.tau=S.num;S.done=S.num-1;S.lastTick=-1;draw();}});')
rep('const og=q.get("g");if(og){$("own").value=og;setOwn(og);}','const og=q.get("g");if(og){$("own").value=og;setOwn(og);}const qn=q.get("num");if(qn){$("num").value=qn;setNum(qn);}')
open(f,'w',encoding='utf-8').write(s)
