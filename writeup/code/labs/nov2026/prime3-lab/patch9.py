s=open('prime3.html',encoding='utf-8').read()
def rep(x,y,c=1):
    global s
    assert s.count(x)==c,(x[:90],s.count(x)); s=s.replace(x,y)
rep('      <option value="ll">19. Lucas–Lehmer wheels (which 2^p − 1 are prime)</option>','''      <option value="ll">19. Lucas–Lehmer wheels (which 2^p − 1 are prime)</option>
      <option value="pattern">20. Pattern machine (choose what it finds)</option>''')
rep('    <div class="ctl wide"><span class="lab">How many: 1 to','''    <div class="ctl" id="patCtl" style="display:none"><label for="pat">Find</label><select id="pat">
      <option value="twin">Twin primes (p, p + 2)</option>
      <option value="prime">Primes</option>
      <option value="cousin">Cousin primes (p, p + 4)</option>
      <option value="sexy">Primes six apart (p, p + 6)</option>
      <option value="germain">Sophie Germain primes (p, 2p + 1)</option>
      <option value="triple">Prime triplets (p, p + 2, p + 6)</option>
      <option value="quad">Prime quadruplets (p, p + 2, p + 6, p + 8)</option>
      <option value="square">Primes of the form n² + 1</option>
      <option value="euler">Euler's n² + n + 41</option>
      <option value="mersenne">Mersenne primes 2^n − 1</option>
    </select></div>
    <div class="ctl wide"><span class="lab">How many: 1 to''')
rep('const RULES={fast:"fast",','''const PATS={prime:{f:[t=>t],a:"t",st:"one tooth every tick",w:"primes"},twin:{f:[t=>t,t=>t+2],a:"t(t + 2)",st:"steps of 3, 5, 7, …",w:"twin primes"},cousin:{f:[t=>t,t=>t+4],a:"t(t + 4)",st:"steps of 5, 7, 9, …",w:"cousin primes"},sexy:{f:[t=>t,t=>t+6],a:"t(t + 6)",st:"steps of 7, 9, 11, …",w:"pairs of primes six apart"},
 germain:{f:[t=>t,t=>2*t+1],a:"t(2t + 1)",st:"steps of 3, 7, 11, …",w:"Sophie Germain primes"},triple:{f:[t=>t,t=>t+2,t=>t+6],a:"t(t + 2)(t + 6)",st:"a product of three numbers",w:"prime triplets"},quad:{f:[t=>t,t=>t+2,t=>t+6,t=>t+8],a:"t(t + 2)(t + 6)(t + 8)",st:"a product of four numbers",w:"prime quadruplets"},
 square:{f:[t=>t*t+1],a:"t² + 1",st:"steps of 1, 3, 5, …",w:"primes of the form n² + 1"},euler:{f:[t=>t*t+t+41],a:"t² + t + 41",st:"steps of 2, 4, 6, …",w:"primes of Euler's form"},mersenne:{f:null,a:"2^t − 1",st:"the position doubles and adds one",w:"candidates for Mersenne primes"}};
function patVals(t){const P=PATS[S.pat];return P.f?P.f.map(g=>g(t)):[];}
function patOk(t){return S.pat==="mersenne"?MX.includes(t):patVals(t).every(isP);}
function patLimit(){if(S.pat==="mersenne")return Math.floor(2*Math.log2(S.N));let t=1;while(t<1e7&&Math.max(...patVals(t+1))<S.N*S.N)t++;return t;}
const RULES={pattern:"pattern",fast:"fast",''')
rep('POSM=["double","fib","pclock","accel","square","flip","slip"];','POSM=["double","fib","pclock","accel","square","flip","slip","pattern"];')
rep('case"slip":return(Math.floor(T/k)*PHI[k]+SL[k][T%k])%k;','case"slip":return(Math.floor(T/k)*PHI[k]+SL[k][T%k])%k;case"pattern":{if(S.pat==="mersenne")return(powmod(2,T,k)-1+k)%k;let r=1%k;for(const g of PATS[S.pat].f)r=r*(g(T)%k)%k;return r;}')
rep('const S={N:30,','const S={pat:"twin",N:30,')
rep('fs:new Int32Array(251),fl:[],q:','pf:[],prun:{cur:0,a:0,best:0,ba:0,bb:0},pbad:0,fs:new Int32Array(251),fl:[],q:')
rep('function clearRec(){S.q=','function clearRec(){S.pf=[];S.prun={cur:0,a:0,best:0,ba:0,bb:0};S.pbad=0;S.q=')
rep('L.H=L.rows*L.cell*(S.v==="drums"?0.62:1)+10;','L.top=S.v==="pattern"?58:0;L.H=L.rows*L.cell*(S.v==="drums"?0.62:1)+10+(S.v==="pattern"?58+56:0);if(S.v==="pattern")L.lim=patLimit();')
a=s.index(' else if(POSM.includes(S.v)){const R=L.cell*0.34,th=R*0.2,n0='); b=s.index(' else if(S.v==="arm"){',a)
seg=s[a:b]
assert seg.count('y=(Math.floor(i/L.cols)+0.5)*L.cell+6')==1
seg=seg.replace('y=(Math.floor(i/L.cols)+0.5)*L.cell+6','y=(Math.floor(i/L.cols)+0.5)*L.cell+6+L.top')
assert seg.rstrip().endswith('ctx.globalAlpha=1;});}')
seg=seg.rstrip()[:-1]+r'''
  if(S.v==="pattern"){const P=PATS[S.pat],vals=patVals(T),q=c.arr&&T>0&&quietAt(T,G),ok=q&&patOk(T),f=x=>x.toLocaleString("en-US"),txt=S.pat==="mersenne"?`2^${f(T)} − 1`:vals.map(f).join("  ·  ");
   ctx.fillStyle=ok?"#0f3a2e":"#121e30";ctx.strokeStyle=ok?C.home:q?C.mers:C.line;ctx.lineWidth=ok?2:1;ctx.beginPath();ctx.rect(6,6,W-12,44);ctx.fill();ctx.stroke();
   label("t = "+f(T),16,28,Math.min(18,W*0.045),C.muted,"left");label(txt,W/2,28,Math.min(22,W*0.055),ok?C.home:C.text);label(ok?"FOUND":q?"no factor":"",W-16,28,Math.min(16,W*0.04),ok?C.home:C.mers,"right");
   const ty=L.H-40,cw=Math.max(2,Math.min(8,W/140)),x1=W-14,span=Math.floor((W-28)/cw);ctx.strokeStyle=C.line;ctx.lineWidth=1;ctx.beginPath();ctx.moveTo(14,ty+18);ctx.lineTo(x1,ty+18);ctx.stroke();label("found on the last "+f(span)+" ticks",14,ty-2,10,C.muted,"left");
   let lastLab=1e9;for(let i=S.pf.length-1;i>=0;i--){const e=S.pf[i],x=x1-(td-e[0])*cw;if(x<14)break;if(e[0]>T)continue;ctx.fillStyle=e[1]?C.home:"#7a6420";ctx.fillRect(x-Math.max(1,cw*0.35),ty+4,Math.max(2,cw*0.7),14);if(S.lab&&lastLab-x>34){label(f(e[0]),x,ty+30,10,e[1]?C.home:C.muted);lastLab=x;}}}}
'''
s=s[:a]+seg+s[b:]
rep(' track(T);showRec(T);const hm=G.filter(k=>homeK(k,T)),hl=',''' if(r==="pattern"){track(T);const P=PATS[S.pat],vals=patVals(T),hm=G.filter(k=>homeK(k,T)),q=T>0&&hm.every(k=>k===1),ok=q&&patOk(T),vt=S.pat==="mersenne"?(T<=50?f(Math.pow(2,T)-1):"a number of "+f(Math.floor(T*Math.LOG10E*Math.LN2)+1)+" digits"):vals.map(f).join(" × ");
  let v="";if(q){if(ok)v=S.pat==="mersenne"?` <span class="g">No wheel is home, and 2<sup>${f(T)}</sup> − 1 is prime.</span>`:` <span class="g">No wheel is home: found ${vals.map(f).join(vals.length>2?", ":" and ")}${vals.length>1?", all prime":", a prime"}.</span>`;
   else if(S.pat==="mersenne")v=` No wheel is home: 2<sup>${f(T)}</sup> − 1 has no factor up to ${S.N}, a candidate${T<6972593?", but it is not prime":""}.`;else{const bad=vals.find(x=>!isP(x));let d=2;while(bad%d)d++;v=` No wheel is home, yet ${f(bad)} = ${f(d)} × ${f(bad/d)} is not prime: the machine is exact only up to tick ${f(S.L.lim)}.`;}}
  $("status").innerHTML=`Tick <b>${f(T)}</b>. The wheels stand on ${P.a} = ${vt}. At home: ${T===0?"all":hm.length>40?hm.slice(0,40).join(", ")+", … ("+hm.length+")":hm.join(", ")}.${v}`;
  const fm=e=>S.pat==="mersenne"?f(e[0]):"("+patVals(e[0]).map(f).join(", ")+")",good=S.pf.filter(e=>e[1]),R=S.prun;
  $("record").innerHTML=`<p><b>Found:</b> <span class="g">${f(good.length)}</span> ${S.pat==="mersenne"?"Mersenne primes among "+f(S.pf.length)+" candidates":P.w}${good.length?`. The last: ${good.slice(-10).map(fm).join(", ")}`:""}.</p><p>${S.pat==="mersenne"?`A quiet tick means that 2<sup>t</sup> − 1 has no factor up to ${S.N}; the largest wheel can only reach t up to ${Math.floor((S.N-1)/2)}.`:`<b>Exact up to tick ${f(S.L.lim)}</b>, as long as every number stays below ${S.N}² = ${f(S.N*S.N)}. After that a quiet tick can hide a product of two primes above ${S.N}: ${f(S.pbad)} such miss${S.pbad===1?"":"es"} so far (amber on the strip).`} The finds start above ${S.N}: a smaller prime is a gear itself.</p><p><b>Most quiet ticks in a row:</b> ${R.best}${R.best?` (${f(R.ba)} to ${f(R.bb)})`:""}.</p>`;
  $("primes").textContent="";if(arrived&&S.snd&&S.run&&ok)beep([1,7,13]);return;}
 track(T);showRec(T);const hm=G.filter(k=>homeK(k,T)),hl=''')
rep('''function track(T){const G=S.L.G,PG=G.filter(k=>PF[k]);if(T<S.done)clearRec();ext(T+1);''','''function track(T){const G=S.L.G,PG=G.filter(k=>PF[k]);if(T<S.done)clearRec();ext(T+1);
 if(rule()==="pattern"){for(let t=Math.max(S.done+1,T-20000);t<=T;t++){const R=S.prun;if(quietAt(t,G)){const ok=patOk(t);S.pf.push([t,ok]);if(!ok&&S.pat!=="mersenne")S.pbad++;if(!R.cur)R.a=t;R.cur++;if(R.cur>R.best){R.best=R.cur;R.ba=R.a;R.bb=t;}}else R.cur=0;}if(S.pf.length>20000)S.pf.splice(0,S.pf.length-20000);S.done=Math.max(S.done,T);return;}''')
rep('function note(){let t=NOTES[S.v]','function note(){if(S.v==="pattern"){const P=PATS[S.pat];return`A machine you can aim. Every wheel stands on tooth ${P.a}, counted around the wheel (${P.st}), so wheel k is home when k divides that number. When no wheel but wheel 1 is home, the number has no factor up to ${S.N}, and below ${S.N}² that makes ${P.f&&P.f.length>1?"each of its parts":"it"} prime: the machine finds ${P.w}${S.pat==="mersenne"?"":" above "+S.N}. Choose under Find what it should look for. Fewer gears start sooner but stay exact for a shorter time; more gears start later and stay exact longer.`;}let t=NOTES[S.v]')
rep('function fresh(){S.tau=0;','function fresh(){$("patCtl").style.display=S.v==="pattern"?"":"none";S.tau=0;')
rep('$("count").addEventListener("input",','$("pat").addEventListener("change",e=>{S.pat=e.target.value;fresh();});\n$("count").addEventListener("input",')
rep('const nn=Number(q.get("n"));','const pt=q.get("pat");if(pt&&PATS[pt]){S.pat=pt;$("pat").value=pt;}const nn=Number(q.get("n"));')
rep('setSpeed(17);$("why").textContent=note();resize();','setSpeed(17);$("patCtl").style.display=S.v==="pattern"?"":"none";$("why").textContent=note();resize();')
s=s.replace(' pattern:"",','')
open('prime3.html','w',encoding='utf-8').write(s)
