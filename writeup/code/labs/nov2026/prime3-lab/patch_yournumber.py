import sys
f=sys.argv[1]
s=open(f,encoding='utf-8').read()
def rep(a,b):
    global s
    assert s.count(a)==1,(s.count(a),a[:70])
    s=s.replace(a,b)
rep('.rec b { color:#fff; }','.rec b { color:#fff; }\n.rec .g { color:var(--green); font-weight:600; }')
rep('function clearRec(){S.done=0;','function clearRec(){S.hit={};S.done=0;')
rep(';t<=T;t++){const l=homeNums(t);\n',';t<=T;t++){const l=homeNums(t);hitNote(t,l);\n')
rep('function showRec(T){','''const HITOFF=new Set(["ll","pascal","duo","tri","wil","luc","np","ec","ch","rc","n2","sq","sf","cnt","inh","mgap"]);
function nFac(){const N=S.N;if(S.nf&&S.nf.N===N)return S.nf;const ps=[],es=[];let m=N;for(let p=2;p*p<=m;p++)if(m%p===0){let e=0;while(m%p===0){m/=p;e++;}ps.push(p);es.push(e);}if(m>1){ps.push(m);es.push(1);}return S.nf={N,ps,es,prime:ps.length===1&&es[0]===1};}
function hitNote(t,l){const F=nFac(),H=S.hit||(S.hit={});for(const p of F.ps)if(H[p]===undefined&&l.includes(p))H[p]=t;if(H.all===undefined&&l.includes(F.N)&&F.ps.every(p=>l.includes(p)))H.all=t;}
function hitBlk(T){const r=rule();if(fitMode()||HITOFF.has(r))return"";const f=x=>x.toLocaleString("en-US"),F=nFac(),H=S.hit||(S.hit={}),G=S.L.G,div=r==="div",hm=homeNums(T),many=F.ps.length>1;
 const head=F.prime?`${f(F.N)} is prime`:`${f(F.N)} = ${F.ps.map((p,i)=>f(p)+(F.es[i]>1?`<sup>${F.es[i]}</sup>`:"")).join(" × ")}`;
 const row=p=>!G.includes(p)?`<p>Gear ${f(p)} is not in this machine</p>`:H[p]!==undefined?`<p>Gear <span class="g">${f(p)}</span> first home at tick <b>${f(H[p])}</b>${hm.includes(p)?", and home now":""}</p>`:`<p>Gear ${f(p)}: not home yet${div?`, due at tick <b>${f(p)}</b>`:""}</p>`;
 const all=F.prime?`<p class="hist">No smaller gear divides it${div?`: at tick ${f(F.N)} only gear 1 and gear ${f(F.N)} are home`:""}.</p>`:`<p class="hist">${H.all!==undefined?`Gear ${f(F.N)} and its prime gear${many?"s":""} were first home together at tick ${f(H.all)}.`:`Gear ${f(F.N)} and its prime gear${many?"s":""} home together: not yet${div?`, due at tick ${f(F.N)}`:""}.`} The number is the largest gear, set under “How many”.</p>`;
 return `<div class="res"><h3>Your number: ${head}</h3>${F.ps.map(row).join("")}${all}</div>`;}
function showRec(T){''')
rep(' $("record").innerHTML=blk("Primes","p",now,S.R.p)',' $("record").innerHTML=hitBlk(T)+blk("Primes","p",now,S.R.p)')
open(f,'w',encoding='utf-8').write(s)
