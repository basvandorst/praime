(function(){
"use strict";
var DATA=__DATA__;
var root=document.documentElement;
function cv(n){return getComputedStyle(root).getPropertyValue(n).trim();}
function hex(c){c=c.replace('#','');if(c.length===3)c=c.split('').map(function(x){return x+x}).join('');return [parseInt(c.slice(0,2),16),parseInt(c.slice(2,4),16),parseInt(c.slice(4,6),16)];}
function mix(a,b,t){return [a[0]+(b[0]-a[0])*t,a[1]+(b[1]-a[1])*t,a[2]+(b[2]-a[2])*t];}
var T={};
function readTheme(){
  ['--kaart','--ink','--ink2','--ink3','--grid','--s1','--s2','--s3','--h0','--h1','--h2','--h3','--dneg','--dmid','--dpos','--c1','--c2','--c3','--c4','--c5','--c6'].forEach(function(k){T[k]=cv(k);});
  T.hs=[hex(T['--h0']),hex(T['--h1']),hex(T['--h2']),hex(T['--h3'])];
  T.dn=hex(T['--dneg']);T.dm=hex(T['--dmid']);T.dp=hex(T['--dpos']);
}
function seqRGB(t){t=Math.max(0,Math.min(1,t));var s=T.hs,x=t*3,i=Math.min(2,Math.floor(x));return mix(s[i],s[i+1],x-i);}
function seq(t){var c=seqRGB(t);return 'rgb('+(c[0]|0)+','+(c[1]|0)+','+(c[2]|0)+')';}
function divRGB(t){t=Math.max(-1,Math.min(1,t));return t<0?mix(T.dm,T.dn,-t):mix(T.dm,T.dp,t);}
function div(t){var c=divRGB(t);return 'rgb('+(c[0]|0)+','+(c[1]|0)+','+(c[2]|0)+')';}
var FONT='"IBM Plex Mono",ui-monospace,monospace', BFONT='"IBM Plex Sans",system-ui,sans-serif';
function nl(x,d){return x.toLocaleString('nl-NL',{minimumFractionDigits:d||0,maximumFractionDigits:d||0});}

/* ---------- primes up to 1e7 ---------- */
var N=10000000, P, G;
function sieve(){
  var s=new Uint8Array(N+1),cnt=0,i,j;
  for(i=2;i*i<=N;i++) if(!s[i]) for(j=i*i;j<=N;j+=i) s[j]=1;
  for(i=2;i<=N;i++) if(!s[i]) cnt++;
  P=new Uint32Array(cnt);cnt=0; for(i=2;i<=N;i++) if(!s[i]) P[cnt++]=i;
  G=new Uint16Array(cnt-1); for(i=0;i<cnt-1;i++) G[i]=P[i+1]-P[i];
}
function idxAbove(x){var lo=0,hi=P.length;while(lo<hi){var m=(lo+hi)>>1;if(P[m]<x)lo=m+1;else hi=m;}return lo;}

/* ---------- canvas plumbing ---------- */
function setup(c){var r=c.getBoundingClientRect(),d=window.devicePixelRatio||1,W=Math.max(200,r.width),H=W*(+c.dataset.ar||0.75);
  c.style.height=H+'px'; c.width=Math.round(W*d); c.height=Math.round(H*d); var x=c.getContext('2d'); x.setTransform(d,0,0,d,0,0);
  x.fillStyle=T['--kaart']; x.fillRect(0,0,W,H); return {x:x,W:W,H:H};}
function axes(x,box,xs,ys,xl,yl){ // xs/ys: {lo,hi,log,ticks:[[v,label]]}
  function sc(a,v,p0,span,flip){var t=a.log?(Math.log(v)-Math.log(a.lo))/(Math.log(a.hi)-Math.log(a.lo)):(v-a.lo)/(a.hi-a.lo);return p0+(flip?span*(1-t):span*t);}
  var X=function(v){return sc(xs,v,box.l,box.w,false)},Y=function(v){return sc(ys,v,box.t,box.h,true)};
  x.font='11px '+FONT; x.lineWidth=1;
  ys.ticks.forEach(function(t){var y=Y(t[0]);x.strokeStyle=T['--grid'];x.beginPath();x.moveTo(box.l,y+.5);x.lineTo(box.l+box.w,y+.5);x.stroke();x.fillStyle=T['--ink2'];x.textAlign='right';x.fillText(t[1],box.l-6,y+3.5);});
  x.strokeStyle=T['--ink3'];x.beginPath();x.moveTo(box.l,box.t+box.h+.5);x.lineTo(box.l+box.w,box.t+box.h+.5);x.stroke();
  xs.ticks.forEach(function(t){var xx=X(t[0]);x.beginPath();x.moveTo(xx+.5,box.t+box.h);x.lineTo(xx+.5,box.t+box.h+4);x.stroke();x.fillStyle=T['--ink2'];x.textAlign='center';x.fillText(t[1],xx,box.t+box.h+16);});
  x.font='11.5px '+BFONT; x.fillStyle=T['--ink2']; x.textAlign='center'; if(xl) x.fillText(xl,box.l+box.w/2,box.t+box.h+33);
  if(yl){x.save();x.translate(12,box.t+box.h/2);x.rotate(-Math.PI/2);x.fillText(yl,0,0);x.restore();}
  return {X:X,Y:Y};
}
function bx(W,H,l,r,t,b){return {l:l,t:t,w:W-l-r,h:H-t-b};}
function label(x,s,px,py,align,color,font){x.font=font||('11.5px '+BFONT);x.fillStyle=color||T['--ink'];x.textAlign=align||'left';x.fillText(s,px,py);}
function pow10(k){return ['1','10','100','10³','10⁴','10⁵','10⁶','10⁷','10⁸','10⁹','10¹⁰','10¹¹'][k];}

var D={}; // drawers: id -> function(c) returns hit(mx,my)
/* 01 kangoeroesprongen */
D.sprong=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,L=W<560?200:400,base=H-34,k=(W-24)/L,hk=Math.min(5.2,(H-60)/34);
  var arcs=[];
  x.strokeStyle=T['--ink3'];x.lineWidth=1;x.beginPath();x.moveTo(12,base+.5);x.lineTo(W-12,base+.5);x.stroke();
  for(var i=0;P[i+1]<=L;i++){var p=P[i],q=P[i+1],g=q-p,cx=12+(p+q)/2*k,rx=g/2*k,ry=g*hk;
    x.strokeStyle=g===2?T['--s2']:g%6===0?T['--s1']:T['--s3'];x.lineWidth=g===2?2.2:1.8;x.beginPath();x.ellipse(cx,base,rx,ry,0,Math.PI,2*Math.PI);x.stroke();arcs.push([p,q,cx,rx,ry]);}
  for(i=0;P[i]<=L;i++){x.fillStyle=T['--ink'];x.beginPath();x.arc(12+P[i]*k,base,2.2,0,7);x.fill();}
  x.font='11px '+FONT;x.fillStyle=T['--ink2'];x.textAlign='center';for(var v=0;v<=L;v+=50)x.fillText(v,12+v*k,base+18);
  return function(mx,my){var best=null,bd=1e9;arcs.forEach(function(a){var dx=(mx-a[2])/a[3],dy=(base-my)/a[4];var e=Math.abs(Math.sqrt(dx*dx+dy*dy)-1)*Math.min(a[3],a[4]);if(my<=base+4&&e<bd){bd=e;best=a;}});
    return best&&bd<8?best[0]+' → '+best[1]+': gat '+(best[1]-best[0]):null;};};
/* 02 koorden mod 30 */
D.koord=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,R=[1,7,11,13,17,19,23,29],cx=W/2,cy=H/2,rad=Math.min(W,H)/2-44,M={},row={},tot=0,i,a,b;
  R.forEach(function(a){row[a]=0;R.forEach(function(b){M[a+'_'+b]=0;});});
  for(i=3;i<P.length-1;i++){a=P[i]%30;b=P[i+1]%30;M[a+'_'+b]++;row[a]++;tot++;}
  function pos(r,o){var t=r/30*2*Math.PI-Math.PI/2;return [cx+(rad+(o||0))*Math.cos(t),cy+(rad+(o||0))*Math.sin(t)];}
  var mx=0;for(var k in M)mx=Math.max(mx,M[k]);
  var list=[];R.forEach(function(a){R.forEach(function(b){var cnt=M[a+'_'+b],ratio=cnt*tot/(row[a]*row[b]);list.push([a,b,cnt,ratio]);});});
  list.sort(function(u,v){return u[2]-v[2];});
  list.forEach(function(e){var A=pos(e[0]),B=pos(e[1]);x.strokeStyle=div(Math.log2(e[3])/1.2);x.globalAlpha=.75;x.lineWidth=0.6+e[2]/mx*13;x.beginPath();
    if(e[0]===e[1]){var o=pos(e[0],22);x.arc(o[0],o[1],14,0,7);}else{x.moveTo(A[0],A[1]);x.quadraticCurveTo(cx+(A[0]+B[0]-2*cx)*.15,cy+(A[1]+B[1]-2*cy)*.15,B[0],B[1]);}x.stroke();});
  x.globalAlpha=1;
  R.forEach(function(r){var p=pos(r);x.fillStyle=T['--kaart'];x.strokeStyle=T['--ink'];x.lineWidth=1.5;x.beginPath();x.arc(p[0],p[1],11,0,7);x.fill();x.stroke();
    var q=pos(r,46);label(x,String(r),q[0],q[1]+4,'center',T['--ink'],'600 12px '+FONT);});
  return function(mx,my){var hit=null;R.forEach(function(r){var p=pos(r);if(Math.hypot(mx-p[0],my-p[1])<16)hit=r;});if(hit===null)return null;
    var e=list.filter(function(l){return l[0]===hit;}).sort(function(u,v){return v[3]-u[3];});
    return 'p ≡ '+hit+' (mod 30): naar zichzelf '+nl(e.filter(function(l){return l[1]===hit})[0][3],2)+'× verwacht; favoriet: '+e[0][1]+' ('+nl(e[0][3],2)+'×)';};};
/* 03 wandeling */
D.wandel=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,n=200000,dx=[1,0,-1,0],dy=[0,-1,0,1],X=0,Y=0,minx=0,maxx=0,miny=0,maxy=0,i,d;
  for(i=0;i<n;i++){d=(G[i]>>1)&3;X+=dx[d];Y+=dy[d];if(X<minx)minx=X;if(X>maxx)maxx=X;if(Y<miny)miny=Y;if(Y>maxy)maxy=Y;}
  var sc=Math.min((W-40)/(maxx-minx),(H-40)/(maxy-miny)),ox=20-minx*sc+((W-40)-(maxx-minx)*sc)/2,oy=20-miny*sc+((H-40)-(maxy-miny)*sc)/2;
  X=0;Y=0;var pts=[];x.lineWidth=0.7;
  for(var seg=0;seg<20;seg++){x.strokeStyle=seq(0.25+seg/19*0.75);x.beginPath();x.moveTo(ox+X*sc,oy+Y*sc);
    for(i=seg*n/20;i<(seg+1)*n/20;i++){d=(G[i]>>1)&3;X+=dx[d];Y+=dy[d];if(i%50===0){x.lineTo(ox+X*sc,oy+Y*sc);pts.push([ox+X*sc,oy+Y*sc,i]);}}x.lineTo(ox+X*sc,oy+Y*sc);x.stroke();}
  x.fillStyle=T['--s2'];x.beginPath();x.arc(ox,oy,4,0,7);x.fill();label(x,'start',ox+8,oy-6,'left',T['--ink']);
  x.fillStyle=T['--ink'];x.beginPath();x.arc(ox+X*sc,oy+Y*sc,4,0,7);x.fill();label(x,'stap 200.000',ox+X*sc+8,oy+Y*sc+16,'left',T['--ink']);
  return function(mx,my){var b=null,bd=1e9;pts.forEach(function(p){var e=Math.hypot(mx-p[0],my-p[1]);if(e<bd){bd=e;b=p;}});return b&&bd<10?'stap '+nl(b[2])+', priem '+nl(P[b[2]]):null;};};
/* 04 afwijking x - theta(x) */
D.afwijk=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,b=bx(W,H,58,14,14,44),th=0,pts=[],i;
  for(i=0;i<P.length;i++){th+=Math.log(P[i]);if(i%300===0||i===P.length-1)pts.push([P[i],P[i]-th]);}
  var A=axes(x,b,{lo:0,hi:N,ticks:[[0,'0'],[2.5e6,'2,5 mln'],[5e6,'5 mln'],[7.5e6,'7,5 mln'],[1e7,'10 mln']]},{lo:-500,hi:6000,ticks:[[0,'0'],[2000,'2.000'],[4000,'4.000'],[6000,'6.000']]},'x','x − θ(x)');
  x.setLineDash([4,4]);x.strokeStyle=T['--ink3'];x.lineWidth=1.2;x.beginPath();for(i=0;i<=200;i++){var v=N*i/200;i?x.lineTo(A.X(v),A.Y(Math.sqrt(v)*1.0)):x.moveTo(A.X(v),A.Y(0));}x.stroke();x.setLineDash([]);
  label(x,'√x',A.X(N)-4,A.Y(Math.sqrt(N))-6,'right',T['--ink2']);
  x.strokeStyle=T['--s1'];x.lineWidth=1.4;x.beginPath();pts.forEach(function(p,j){j?x.lineTo(A.X(p[0]),A.Y(p[1])):x.moveTo(A.X(p[0]),A.Y(p[1]));});x.stroke();
  return function(mx){var b=null,bd=1e9;pts.forEach(function(p){var e=Math.abs(A.X(p[0])-mx);if(e<bd){bd=e;b=p;}});return b?'x = '+nl(b[0])+': x − θ(x) = '+nl(b[1],1)+', √x = '+nl(Math.sqrt(b[0]),0):null;};};
/* 05 overgangsmatrix */
function trans(maxg){var K=maxg/2,M=new Float64Array(K*K),i,a,b;for(i=1;i<G.length-1;i++){a=G[i]>>1;b=G[i+1]>>1;if(a<=K&&b<=K)M[(a-1)*K+(b-1)]++;}return {K:K,M:M};}
function matrixFrame(x,W,H,K,lab){var size=Math.min(W-60,H-56),l=48+(W-60-size)/2,t=8,cs=size/K;
  x.font='10.5px '+FONT;x.fillStyle=T['--ink2'];for(var g=6;g<=2*K;g+=6){x.textAlign='center';x.fillText(g,l+(g/2-0.5)*cs,t+size+14);x.textAlign='right';x.fillText(g,l-5,t+(g/2-0.5)*cs+3.5);}
  label(x,lab[0],l+size/2,t+size+32,'center',T['--ink2']);x.save();x.translate(14,t+size/2);x.rotate(-Math.PI/2);label(x,lab[1],0,0,'center',T['--ink2']);x.restore();
  return {l:l,t:t,cs:cs,size:size};}
D.matrix=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,tm=trans(60),K=tm.K,M=tm.M,mx=0,i,j;for(i=0;i<K*K;i++)mx=Math.max(mx,M[i]);
  var f=matrixFrame(x,W,H,K,['volgend gat','dit gat']);
  for(i=0;i<K;i++)for(j=0;j<K;j++){var v=M[i*K+j];x.fillStyle=v?seq(Math.log(1+v)/Math.log(1+mx)):T['--kaart'];x.fillRect(f.l+j*f.cs+.5,f.t+i*f.cs+.5,f.cs-1,f.cs-1);}
  return function(mx_,my){var j=Math.floor((mx_-f.l)/f.cs),i=Math.floor((my-f.t)/f.cs);if(i<0||j<0||i>=K||j>=K)return null;return 'gat '+(2*i+2)+' gevolgd door gat '+(2*j+2)+': '+nl(M[i*K+j])+' keer';};};
D.verhouding=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,tm=trans(60),K=tm.K,M=tm.M,r=new Float64Array(K),co=new Float64Array(K),tot=0,i,j;
  for(i=0;i<K;i++)for(j=0;j<K;j++){r[i]+=M[i*K+j];co[j]+=M[i*K+j];tot+=M[i*K+j];}
  var f=matrixFrame(x,W,H,K,['volgend gat','dit gat']),R=new Float64Array(K*K);
  for(i=0;i<K;i++)for(j=0;j<K;j++){var e=r[i]*co[j]/tot,v=M[i*K+j];R[i*K+j]=e>0?v/e:0;
    if(e<15){x.fillStyle=T['--grid'];}else x.fillStyle=v===0?div(-1):div(Math.log2(v/e)/1.2);
    x.fillRect(f.l+j*f.cs+.5,f.t+i*f.cs+.5,f.cs-1,f.cs-1);}
  return function(mx_,my){var j=Math.floor((mx_-f.l)/f.cs),i=Math.floor((my-f.t)/f.cs);if(i<0||j<0||i>=K||j>=K)return null;return 'gat '+(2*i+2)+' → '+(2*j+2)+': '+nl(R[i*K+j],2)+'× wat toeval geeft ('+nl(M[i*K+j])+' keer)';};};
/* 07 laatste cijfer */
D.cijfer=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,Dg=[1,3,7,9],M={},i,a,b;Dg.forEach(function(a){Dg.forEach(function(b){M[a+''+b]=0;});});
  for(i=3;i<P.length-1;i++)M[(P[i]%10)+''+(P[i+1]%10)]++;
  var size=Math.min(W-80,H-60),l=56+(W-80-size)/2,t=10,cs=size/4,cells=[];
  Dg.forEach(function(a,ia){var rs=0;Dg.forEach(function(b){rs+=M[a+''+b];});Dg.forEach(function(b,ib){var pct=M[a+''+b]/rs*100;cells.push([a,b,pct,M[a+''+b]]);
    x.fillStyle=div((pct-25)/9);x.fillRect(l+ib*cs+1,t+ia*cs+1,cs-2,cs-2);label(x,nl(pct,1)+'%',l+ib*cs+cs/2,t+ia*cs+cs/2+6,'center',T['--ink'],'600 '+Math.max(13,Math.min(20,cs/5))+'px '+FONT);});
    label(x,String(a),l-12,t+ia*cs+cs/2+5,'right',T['--ink'],'600 14px '+FONT);label(x,String(a),l+ia*cs+cs/2,t+size+20,'center',T['--ink'],'600 14px '+FONT);});
  label(x,'laatste cijfer van de volgende priem',l+size/2,t+size+40,'center',T['--ink2']);
  x.save();x.translate(16,t+size/2);x.rotate(-Math.PI/2);label(x,'laatste cijfer van p',0,0,'center',T['--ink2']);x.restore();
  return function(mx,my){var j=Math.floor((mx-l)/cs),i=Math.floor((my-t)/cs);if(i<0||j<0||i>3||j>3)return null;var e=cells[i*4+j];return '…'+e[0]+' gevolgd door …'+e[1]+': '+nl(e[3])+' keer ('+nl(e[2],1)+'%)';};};
/* 08 recurrentie */
D.recur=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,K=360,st=idxAbove(1e6),size=Math.min(W,H)-28,l=(W-size)/2,t=14;
  var img=x.createImageData(K,K),bgc=hex(T['--kaart']),i,j;
  for(i=0;i<K;i++)for(j=0;j<K;j++){var o=(i*K+j)*4,g=G[st+i],eq=g===G[st+j],col=eq?seqRGB(0.35+Math.min(1,g/40)*0.65):bgc;img.data[o]=col[0];img.data[o+1]=col[1];img.data[o+2]=col[2];img.data[o+3]=255;}
  var tmp=document.createElement('canvas');tmp.width=K;tmp.height=K;tmp.getContext('2d').putImageData(img,0,0);x.imageSmoothingEnabled=false;x.drawImage(tmp,l,t,size,size);
  x.strokeStyle=T['--ink3'];x.strokeRect(l-.5,t-.5,size+1,size+1);
  return function(mx,my){var j=Math.floor((mx-l)/size*K),i=Math.floor((my-t)/size*K);if(i<0||j<0||i>=K||j>=K)return null;return 'gat '+(i+1)+' ('+G[st+i]+') en gat '+(j+1)+' ('+G[st+j]+') na 1.000.000'+(G[st+i]===G[st+j]?': gelijk':'');};};
/* 09 wiel mod 210 */
D.wiel=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,rows=Math.round(+c.dataset.rows||260),l=40,t=8,cw=(W-l-10)/210,ch=(H-t-36)/rows,i;
  for(i=4;i<P.length-1&&P[i]<210*rows;i++){var p=P[i],r=Math.floor(p/210),col=p%210;x.fillStyle=seq(Math.min(1,G[i]/36));x.fillRect(l+col*cw,t+r*ch,Math.max(cw,1),Math.max(ch,1));}
  x.font='10.5px '+FONT;x.fillStyle=T['--ink2'];x.textAlign='center';[0,30,60,90,120,150,180,210].forEach(function(v){x.fillText(v,l+v*cw,t+rows*ch+14);});
  label(x,'p mod 210',l+105*cw,t+rows*ch+30,'center',T['--ink2']);x.textAlign='right';x.font='10.5px '+FONT;x.fillText('0',l-5,t+8);x.fillText(nl(210*rows/1000)+'k',l-5,t+rows*ch);
  return function(mx,my){var col=Math.floor((mx-l)/cw),r=Math.floor((my-t)/ch);if(col<0||col>=210||r<0||r>=rows)return null;var p=r*210+col,k=idxAbove(p);if(P[k]!==p)return 'kolom '+col+': '+nl(p)+' is geen priem';return 'priem '+nl(p)+', gat erna '+G[k];};};
/* 10 behang */
D.behang=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,K=400,st=idxAbove(1e6),img=x.createImageData(K,K),i;
  for(i=0;i<K*K;i++){var g=G[st+i],m=g/Math.log(P[st+i]),col=seqRGB(Math.min(1,m/3.2));img.data[4*i]=col[0];img.data[4*i+1]=col[1];img.data[4*i+2]=col[2];img.data[4*i+3]=255;}
  var tmp=document.createElement('canvas');tmp.width=K;tmp.height=K;tmp.getContext('2d').putImageData(img,0,0);var size=Math.min(W,H)-28,l=(W-size)/2,t=14;x.imageSmoothingEnabled=false;x.drawImage(tmp,l,t,size,size);
  return function(mx,my){var j=Math.floor((mx-l)/size*K),i=Math.floor((my-t)/size*K);if(i<0||j<0||i>=K||j>=K)return null;var k=st+i*K+j;return 'priem '+nl(P[k])+': gat '+G[k]+', merit '+nl(G[k]/Math.log(P[k]),2);};};
/* 11 histogram */
D.histo=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,b=bx(W,H,56,12,12,44),cnt=new Float64Array(121),i;for(i=1;i<G.length;i++)if(G[i]<=120)cnt[G[i]]++;
  var A=axes(x,b,{lo:0,hi:122,ticks:[[6,'6'],[30,'30'],[60,'60'],[90,'90'],[120,'120']]},{lo:1,hi:2e5,log:1,ticks:[[1,'1'],[100,'100'],[1e4,'10⁴'],[1e5,'10⁵']]},'gat','aantal (log)');
  var bw=Math.max(1.5,(A.X(2)-A.X(0))-2),bars=[];
  for(var g=2;g<=120;g+=2){if(!cnt[g])continue;x.fillStyle=g%6===0?T['--s1']:g%6===2?T['--s2']:T['--s3'];var X0=A.X(g)-bw/2,Y0=A.Y(cnt[g]);x.fillRect(X0,Y0,bw,A.Y(1)-Y0);bars.push([g,X0,bw]);}
  return function(mx,my){for(var k=0;k<bars.length;k++){var e=bars[k];if(mx>=e[1]-1&&mx<=e[1]+e[2]+1)return 'gat '+e[0]+': '+nl(cnt[e[0]])+' keer';}return null;};};
/* 12 merit */
D.merit=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,b=bx(W,H,56,12,12,44),nb=120,bw=0.05,h=new Float64Array(nb),n=0,st=idxAbove(1e5),i;
  for(i=st;i<G.length;i++){var m=G[i]/Math.log(P[i]);var k=Math.floor(m/bw);if(k<nb)h[k]++;n++;}
  var A=axes(x,b,{lo:0,hi:6,ticks:[[0,'0'],[1,'1'],[2,'2'],[3,'3'],[4,'4'],[5,'5'],[6,'6']]},{lo:0,hi:1.4,ticks:[[0,'0'],[0.5,'0,5'],[1,'1'],[1.4,'']]},'gat / ln p','dichtheid');
  var bars=[];for(k=0;k<nb;k++){var d=h[k]/n/bw;x.fillStyle=T['--s1'];var X0=A.X(k*bw)+0.5,X1=A.X((k+1)*bw)-0.5;x.fillRect(X0,A.Y(Math.min(d,1.4)),X1-X0,A.Y(0)-A.Y(Math.min(d,1.4)));bars.push([k,X0,X1,d]);}
  x.strokeStyle=T['--s2'];x.lineWidth=2;x.setLineDash([6,4]);x.beginPath();for(var v=0;v<=6;v+=0.02)v?x.lineTo(A.X(v),A.Y(Math.exp(-v))):x.moveTo(A.X(0),A.Y(1));x.stroke();x.setLineDash([]);
  label(x,'e^(−x), Cramérs model',A.X(1.6),A.Y(0.45),'left',T['--ink']);
  return function(mx){for(var k=0;k<bars.length;k++){var e=bars[k];if(mx>=e[1]-.5&&mx<=e[2]+.5)return 'merit '+nl(e[0]*bw,2)+'–'+nl((e[0]+1)*bw,2)+': dichtheid '+nl(e[3],3)+', Cramér '+nl(Math.exp(-(e[0]+.5)*bw),3);}return null;};};
/* 13 verhouding r */
D.ratio=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,b=bx(W,H,56,12,12,44),nb=200,h=new Float64Array(nb),n=0,st=idxAbove(1e5),i;
  for(i=st;i<G.length-1;i++){var a=G[i],bb=G[i+1],r=Math.min(a,bb)/Math.max(a,bb);h[Math.min(nb-1,Math.floor(r*nb))]++;n++;}
  var A=axes(x,b,{lo:0,hi:1,ticks:[[0,'0'],[1/3,'⅓'],[0.5,'½'],[2/3,'⅔'],[1,'1']]},{lo:0,hi:8,ticks:[[0,'0'],[2,'2'],[4,'4'],[6,'6'],[8,'8']]},'r = kleinste / grootste van twee opeenvolgende gaten','dichtheid');
  var bars=[];for(var k=0;k<nb;k++){var d=h[k]/n*nb;x.fillStyle=T['--s1'];var X0=A.X(k/nb),X1=A.X((k+1)/nb);x.fillRect(X0,A.Y(Math.min(d,8)),Math.max(1,X1-X0-0.3),A.Y(0)-A.Y(Math.min(d,8)));bars.push([k,X0,X1,d]);}
  x.strokeStyle=T['--s2'];x.lineWidth=2;x.setLineDash([6,4]);x.beginPath();for(var v=0;v<=1;v+=0.005)v?x.lineTo(A.X(v),A.Y(2/((1+v)*(1+v)))):x.moveTo(A.X(0),A.Y(2));x.stroke();x.setLineDash([]);
  label(x,'2/(1+r)², toeval',A.X(0.72),A.Y(1.55)-6,'left',T['--ink']);
  return function(mx){for(var k=0;k<bars.length;k++){var e=bars[k];if(mx>=e[1]&&mx<=e[2])return 'r ≈ '+nl(e[0]/nb,3)+': dichtheid '+nl(e[3],2);}return null;};};
/* 14 autocorrelatie */
D.auto=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,b=bx(W,H,60,12,12,44),st=idxAbove(1e5),n=G.length-st-64,m=0,v=0,i,k,K=48,ac=[];
  for(i=st;i<st+n;i++)m+=G[i];m/=n;for(i=st;i<st+n;i++)v+=(G[i]-m)*(G[i]-m);v/=n;
  for(k=1;k<=K;k++){var sum=0;for(i=st;i<st+n;i++)sum+=(G[i]-m)*(G[i+k]-m);ac.push(sum/n/v);}
  var A=axes(x,b,{lo:0,hi:K+1,ticks:[[1,'1'],[6,'6'],[12,'12'],[24,'24'],[36,'36'],[48,'48']]},{lo:-0.04,hi:0.015,ticks:[[-0.04,'−0,04'],[-0.02,'−0,02'],[0,'0'],[0.01,'0,01']]},'afstand k (in priemen)','correlatie van g(n) en g(n+k)');
  var bw=Math.max(2,A.X(1)-A.X(0)-2),bars=[];ac.forEach(function(a,j){var X0=A.X(j+1)-bw/2;x.fillStyle=a<0?T['--s1']:T['--s2'];x.fillRect(X0,Math.min(A.Y(a),A.Y(0)),bw,Math.abs(A.Y(a)-A.Y(0)));bars.push([j+1,X0,a]);});
  return function(mx){for(var j=0;j<bars.length;j++){var e=bars[j];if(mx>=e[1]-1&&mx<=e[1]+bw+1)return 'k = '+e[0]+': correlatie '+nl(e[2],4);}return null;};};
/* 15 records (embedded, to 1e11) */
D.record=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,b=bx(W,H,52,14,12,44),R=DATA.records.filter(function(r){return r[1]>=3;});
  var A=axes(x,b,{lo:3,hi:2e11,log:1,ticks:[[10,'10'],[1e3,'10³'],[1e5,'10⁵'],[1e7,'10⁷'],[1e9,'10⁹'],[1e11,'10¹¹']]},{lo:0,hi:700,ticks:[[0,'0'],[200,'200'],[400,'400'],[600,'600']]},'p (begin van het recordgat)','lengte van het gat');
  function curve(f,col,dash,lab){x.strokeStyle=col;x.lineWidth=1.6;x.setLineDash(dash);x.beginPath();for(var e=Math.log(3);e<=Math.log(2e11);e+=0.05){var v=f(Math.exp(e));e===Math.log(3)?x.moveTo(A.X(Math.exp(e)),A.Y(v)):x.lineTo(A.X(Math.exp(e)),A.Y(v));}x.stroke();x.setLineDash([]);
    label(x,lab,A.X(2e11)-4,A.Y(f(2e11))-8,'right',T['--ink']);}
  curve(function(p){return Math.pow(Math.log(p),2)},T['--s2'],[6,4],'(ln p)², Cramér');curve(function(p){return 1.1229*Math.pow(Math.log(p),2)},T['--ink3'],[2,3],'');
  label(x,'2e^(−γ)·(ln p)², Granville',A.X(3e8),A.Y(1.1229*Math.pow(Math.log(3e8),2))-14,'right',T['--ink2']);
  var pts=R.map(function(r){return [A.X(r[1]),A.Y(r[0]),r];});
  pts.forEach(function(p){x.fillStyle=T['--s1'];x.strokeStyle=T['--kaart'];x.lineWidth=2;x.beginPath();x.arc(p[0],p[1],4,0,7);x.fill();x.stroke();});
  var last=pts[pts.length-1];label(x,last[2][0]+' na '+nl(last[2][1]),last[0]-8,last[1]-8,'right',T['--ink'],'600 11.5px '+BFONT);
  return function(mx,my){var b_=null,bd=1e9;pts.forEach(function(p){var e=Math.hypot(mx-p[0],my-p[1]);if(e<bd){bd=e;b_=p;}});if(!b_||bd>12)return null;var r=b_[2];return 'gat '+r[0]+' na '+nl(r[1])+' (g/(ln p)² = '+nl(r[0]/Math.pow(Math.log(r[1]),2),3)+')';};};
/* 16 kampioenen */
D.kampioen=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,b=bx(W,H,52,44,12,44),C=DATA.cum,gs=[2,4,6,10,12,30],cols=['--c1','--c2','--c3','--c4','--c5','--c6'];
  var A=axes(x,b,{lo:1e3,hi:1e11,log:1,ticks:[[1e3,'10³'],[1e5,'10⁵'],[1e7,'10⁷'],[1e9,'10⁹'],[1e11,'10¹¹']]},{lo:0,hi:0.3,ticks:[[0,'0%'],[0.1,'10%'],[0.2,'20%'],[0.3,'30%']]},'x','aandeel van alle gaten tot x');
  gs.forEach(function(g,j){x.strokeStyle=T[cols[j]];x.lineWidth=2;x.beginPath();C.forEach(function(r,i){var v=(r.h[g]||0)/r.n;i?x.lineTo(A.X(r.x),A.Y(v)):x.moveTo(A.X(r.x),A.Y(v));});x.stroke();
    var l=C[C.length-1];label(x,'gat '+g,A.X(l.x)+6,A.Y((l.h[g]||0)/l.n)+4,'left',T['--ink']);});
  return function(mx){var b_=null,bd=1e9;C.forEach(function(r){var e=Math.abs(A.X(r.x)-mx);if(e<bd){bd=e;b_=r;}});if(!b_)return null;return 'x = '+nl(b_.x)+': '+gs.map(function(g){return g+': '+nl(100*(b_.h[g]||0)/b_.n,1)+'%'}).join(' · ');};};
/* 17 stroom (interval composition) */
D.stroom=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,b=bx(W,H,52,12,12,44),C=DATA.cum,cls=[[2,2],[4,4],[6,6],[8,12],[14,28],[30,58],[60,9999]],names=['2','4','6','8–12','14–28','30–58','≥ 60'];
  var rows=[];for(var i=1;i<C.length;i++){var n=C[i].n-C[i-1].n,sh=cls.map(function(cl){var t=0;for(var g in C[i].h){g=+g;if(g>=cl[0]&&g<=cl[1])t+=(C[i].h[g]||0)-(C[i-1].h[g]||0);}return t/n;});rows.push({x:Math.sqrt(C[i].x*C[i-1].x),s:sh});}
  var A=axes(x,b,{lo:rows[0].x,hi:rows[rows.length-1].x,log:1,ticks:[[1e4,'10⁴'],[1e6,'10⁶'],[1e8,'10⁸'],[1e10,'10¹⁰']]},{lo:0,hi:1,ticks:[[0,'0%'],[0.25,'25%'],[0.5,'50%'],[0.75,'75%'],[1,'100%']]},'x (gaten in het interval rond x)','aandeel');
  for(var k=cls.length-1;k>=0;k--){x.fillStyle=seq(0.08+k/(cls.length-1)*0.92);x.beginPath();rows.forEach(function(r,i){var top=r.s.slice(0,k+1).reduce(function(a,b){return a+b},0);i?x.lineTo(A.X(r.x),A.Y(top)):x.moveTo(A.X(r.x),A.Y(top));});
    x.lineTo(A.X(rows[rows.length-1].x),A.Y(0));x.lineTo(A.X(rows[0].x),A.Y(0));x.closePath();x.fill();}
  // separators
  x.strokeStyle=T['--kaart'];x.lineWidth=1.5;for(k=0;k<cls.length-1;k++){x.beginPath();rows.forEach(function(r,i){var top=r.s.slice(0,k+1).reduce(function(a,b){return a+b},0);i?x.lineTo(A.X(r.x),A.Y(top)):x.moveTo(A.X(r.x),A.Y(top));});x.stroke();}
  var lg=document.getElementById('lg-stroom');if(lg&&!lg.dataset.done){lg.innerHTML=names.map(function(nm,k){return '<span><i class="sq" style="background:'+seq(0.08+k/(cls.length-1)*0.92)+'"></i>gat '+nm+'</span>';}).join('');}
  else if(lg){[].forEach.call(lg.querySelectorAll('.sq'),function(e,k){e.style.background=seq(0.08+k/(cls.length-1)*0.92);});}
  return function(mx){var b_=null,bd=1e9;rows.forEach(function(r){var e=Math.abs(A.X(r.x)-mx);if(e<bd){bd=e;b_=r;}});return b_?'rond x = '+nl(Math.round(b_.x))+': '+names.map(function(n,k){return n+' '+nl(100*b_.s[k],1)+'%'}).join(' · '):null;};};
/* 18 Sacks-spiraal */
D.sacks=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,M=+c.dataset.max||40000,cx=W/2,cy=H/2,sc=(Math.min(W,H)/2-10)/Math.sqrt(M),pts=[];
  for(var i=1;i<P.length&&P[i]<=M;i++){var p=P[i],r=Math.sqrt(p),t=2*Math.PI*r,g=G[i],px=cx+sc*r*Math.cos(t),py=cy-sc*r*Math.sin(t);
    x.fillStyle=g===2?T['--s2']:g===4?T['--s3']:g===6?T['--s1']:T['--ink3'];x.beginPath();x.arc(px,py,g<=6?1.9:1.3,0,7);x.fill();pts.push([px,py,p,g]);}
  return function(mx,my){var b_=null,bd=1e9;pts.forEach(function(p){var e=Math.hypot(mx-p[0],my-p[1]);if(e<bd){bd=e;b_=p;}});return b_&&bd<6?'priem '+nl(b_[2])+', gat erna '+b_[3]:null;};};
/* 19 golfvorm */
D.golf=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,st=idxAbove(1e6),n=Math.floor(W-20),mid=H/2,k=(H/2-12)/120,i;
  x.strokeStyle=T['--grid'];x.beginPath();x.moveTo(10,mid+.5);x.lineTo(W-10,mid+.5);x.stroke();
  for(i=0;i<n;i++){var g=G[st+i];x.fillStyle=seq(0.2+Math.min(1,g/60)*0.8);x.fillRect(10+i,mid-g*k,1,2*g*k);}
  return function(mx){var i=Math.floor(mx-10);if(i<0||i>=n)return null;return 'priem '+nl(P[st+i])+': gat '+G[st+i];};};
/* 20 diffractie */
function fft(re,im){var n=re.length,i,j,k,len;for(i=1,j=0;i<n;i++){var bit=n>>1;for(;j&bit;bit>>=1)j^=bit;j^=bit;if(i<j){var t=re[i];re[i]=re[j];re[j]=t;t=im[i];im[i]=im[j];im[j]=t;}}
  for(len=2;len<=n;len<<=1){var ang=-2*Math.PI/len,wr=Math.cos(ang),wi=Math.sin(ang);for(i=0;i<n;i+=len){var cr=1,ci=0;for(k=0;k<len/2;k++){var a=i+k,b=a+len/2,xr=re[b]*cr-im[b]*ci,xi=re[b]*ci+im[b]*cr;re[b]=re[a]-xr;im[b]=im[a]-xi;re[a]+=xr;im[a]+=xi;var nr=cr*wr-ci*wi;ci=cr*wi+ci*wr;cr=nr;}}}}
var SPEC=null;
D.diffr=function(c){var s=setup(c),x=s.x,W=s.W,H=s.H,b=bx(W,H,56,12,22,44),n=1<<20;
  if(!SPEC){var re=new Float64Array(n),im=new Float64Array(n),i,st=idxAbove(1e6),cnt=0;for(i=st;P[i]<1e6+n;i++){re[P[i]-1e6]=1;cnt++;}var mean=cnt/n;for(i=0;i<n;i++)re[i]-=mean;fft(re,im);SPEC=new Float64Array(n/2);for(i=0;i<n/2;i++)SPEC[i]=(re[i]*re[i]+im[i]*im[i])/cnt;}
  var A=axes(x,b,{lo:0,hi:0.5,ticks:[[0,'0'],[1/6,'1/6'],[0.25,'1/4'],[1/3,'1/3'],[0.5,'1/2']]},{lo:0.01,hi:3e5,log:1,ticks:[[0.01,'0,01'],[1,'1'],[100,'100'],[1e4,'10⁴']]},'frequentie (cycli per getal)','vermogen (log)');
  var px=Math.floor(b.w),mxv=new Float64Array(px);for(var i=1;i<n/2;i++){var k=Math.floor(i/(n/2)*px);if(SPEC[i]>mxv[k])mxv[k]=SPEC[i];}
  x.fillStyle=T['--s1'];for(k=0;k<px;k++){var v=Math.max(0.01,mxv[k]);x.fillRect(b.l+k,A.Y(v),1,A.Y(0.01)-A.Y(v));}
  [[1/2,'½'],[1/3,'⅓'],[1/6,'⅙'],[1/5,'⅕'],[2/5,'⅖'],[1/10,'1/10'],[3/10,'3/10'],[1/7,'1/7']].forEach(function(f){var i=Math.round(f[0]*n);var v=Math.max(SPEC[i]||0,SPEC[i-1]||0,SPEC[i+1]||0);if(v>5)label(x,f[1],A.X(f[0]),A.Y(v)-5,'center',T['--ink'],'600 11px '+FONT);});
  return function(mx){var k=Math.floor(mx-b.l);if(k<0||k>=px)return null;return 'frequentie ≈ '+nl((k+.5)/px*0.5,4)+': vermogen '+nl(mxv[k],1);};};

/* ---------- run ---------- */
var hits={},order=Object.keys(D);
function drawOne(id){var c=document.getElementById('cv-'+id);if(!c)return;try{hits[id]=D[id](c);}catch(e){console.error(id,e);}}
function drawAll(){readTheme();var i=0;(function step(){if(i>=order.length)return;drawOne(order[i++]);setTimeout(step,0);})();}
var tip=document.getElementById('tip');
document.addEventListener('pointermove',function(e){var c=e.target;if(!c.classList||!c.classList.contains('gv')){tip.hidden=true;return;}
  var r=c.getBoundingClientRect(),h=hits[c.id.slice(3)],t=h?h(e.clientX-r.left,e.clientY-r.top):null;if(!t){tip.hidden=true;return;}
  tip.textContent=t;tip.hidden=false;var w=tip.offsetWidth,hh=tip.offsetHeight,X=e.clientX+14,Y=e.clientY+14;if(X+w>innerWidth-8)X=e.clientX-w-14;if(Y+hh>innerHeight-8)Y=e.clientY-hh-14;tip.style.left=Math.max(8,X)+'px';tip.style.top=Math.max(8,Y)+'px';},{passive:true});
document.addEventListener('scroll',function(){tip.hidden=true;},{passive:true});
function start(){sieve();drawAll();
  var mq=window.matchMedia('(prefers-color-scheme: dark)');if(mq.addEventListener)mq.addEventListener('change',drawAll);
  new MutationObserver(drawAll).observe(root,{attributes:true,attributeFilter:['data-theme','class']});
  var lastW=0,to=null;window.addEventListener('resize',function(){clearTimeout(to);to=setTimeout(function(){if(Math.abs(innerWidth-lastW)>20){lastW=innerWidth;drawAll();}},200);});lastW=innerWidth;}
if(document.readyState==='loading')document.addEventListener('DOMContentLoaded',start);else start();
})();
