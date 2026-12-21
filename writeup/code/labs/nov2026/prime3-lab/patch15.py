p='prime3.html'; s=open(p).read()
def rep(old,new,cnt=1):
    global s
    assert s.count(old)==cnt,(s.count(old),old[:70]); s=s.replace(old,new)
rep('''L.top=S.v==="pattern"?58:S.v==="pascal"||S.v==="duo"?84:0;''','''L.top=S.v==="pattern"?58:S.v==="pascal"?214:S.v==="duo"?84:0;''')
rep('''(S.v==="pattern"?58+56:S.v==="pascal"||S.v==="duo"?84:0);''','''(S.v==="pattern"?58+56:S.v==="pascal"?214:S.v==="duo"?84:0);''')
rep('''function drawPas(L,W,T){''','''const PTR={key:"",rows:[],last:null},PSH=[];for(let i=0;i<16;i++)PSH.push(`hsl(212,62%,${30+3*i}%)`);
function pasTri(T,r){const key=T+"|"+r;if(PTR.key===key)return PTR;PTR.key=key;const nr=Math.min(T,96),rows=[];let cur=new Int32Array(r);cur[0]=1%T;for(let t=0;t<=T;t++){if(t>0){const nx=new Int32Array(r);for(let k=0;k<r;k++)nx[k]=(cur[k]+cur[(k+r-1)%r])%T;cur=nx;}if(t<T&&rows.length<nr&&t===Math.floor(rows.length*T/nr))rows.push(cur);}PTR.rows=rows;PTR.last=cur;return PTR;}
function drawTri(W,T,Q){const f=x=>x.toLocaleString("en-US"),P=pasTri(T,Q.r),y0=100,H=92,bw=(W-12)/Q.r,rh=H/P.rows.length;label("all "+f(T)+" turns of this ring, from the top down; the last turn is the bottom row",8,91,Math.min(11,W*0.029),C.muted,"left");
 ctx.fillStyle="#0b1422";ctx.fillRect(6,y0,W-12,H);for(let i=0;i<P.rows.length;i++){const row=P.rows[i],y=y0+i*rh;for(let k=0;k<Q.r;k++){const v=row[k];if(v){ctx.fillStyle=PSH[Math.min(15,Math.floor(16*v/T))];ctx.fillRect(6+k*bw,y,bw-1,rh+0.5);}}}
 for(let k=0;k<Q.r;k++){const v=P.last[k],must=k===0||k===Q.j;ctx.fillStyle=v===0?"#16243a":must&&v===1?C.home:"#c2566b";ctx.fillRect(6+k*bw,y0+H+4,bw-1,10);}}
function drawPas(L,W,T){''')
rep('''label(duo&&i===1&&good?"−1":f(Number(v)),x0+i*cw+cw/2,53,Math.max(8,Math.min(15,cw*0.36)),good?(must?C.home:C.muted):"#fca5a5");}}''','''label(duo&&i===1&&good?"−1":f(Number(v)),x0+i*cw+cw/2,53,Math.max(8,Math.min(15,cw*0.36)),good?(must?C.home:C.muted):"#fca5a5");}if(!duo)drawTri(W,T,Q);}''')
open(p,'w').write(s); print('ok')
