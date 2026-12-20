(function(){
"use strict";
var root=document.documentElement;
function cv(n){return getComputedStyle(root).getPropertyValue(n).trim();}
var C={};function readTheme(){['--kaart','--ink','--ink2','--ink3','--s1','--s2','--s3','--faint','--h1','--h3','--c1','--c2','--c3','--c4'].forEach(function(k){C[k]=new THREE.Color(cv(k));});C.dark=C['--kaart'].getHSL({}).l<0.3;}
function nl(x,d){return Number(x).toLocaleString('nl-NL',{maximumFractionDigits:d||0});}
/* sieve */
var NMAX=2000000,isP=new Uint8Array(NMAX+1),PR=[];(function(){var c=new Uint8Array(NMAX+1),i,j;for(i=2;i*i<=NMAX;i++)if(!c[i])for(j=i*i;j<=NMAX;j+=i)c[j]=1;for(i=2;i<=NMAX;i++)if(!c[i]){isP[i]=1;PR.push(i);}})();
/* round point sprite */
var dot=(function(){var c=document.createElement('canvas');c.width=c.height=64;var x=c.getContext('2d');x.fillStyle='#fff';x.beginPath();x.arc(32,32,29,0,7);x.fill();var t=new THREE.CanvasTexture(c);return t;})();
function points(pos,col,size,opts){opts=opts||{};var g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.Float32BufferAttribute(pos,3));g.setAttribute('color',new THREE.Float32BufferAttribute(col,3));
  var m=new THREE.PointsMaterial({size:size,vertexColors:true,map:dot,alphaTest:0.35,transparent:!!opts.opacity,opacity:opts.opacity||1,depthWrite:!opts.opacity,sizeAttenuation:true});var p=new THREE.Points(g,m);p.userData.labels=opts.labels||null;return p;}
function pushC(arr,c){arr.push(c.r,c.g,c.b);}
function lines(pos,color,opacity){var g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.Float32BufferAttribute(pos,3));return new THREE.LineSegments(g,new THREE.LineBasicMaterial({color:color,transparent:opacity<1,opacity:opacity}));}
function polyline(pos,color,opacity){var g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.Float32BufferAttribute(pos,3));return new THREE.Line(g,new THREE.LineBasicMaterial({color:color,transparent:true,opacity:opacity}));}
function seqC(t){return C['--h1'].clone().lerp(C['--h3'],Math.max(0,Math.min(1,t)));}
function divisors(n){var d=0;for(var i=1;i*i<=n;i++)if(n%i===0)d+=(i*i===n)?1:2;return d;}

/* ---------------- variants ---------------- */
var V=[
{id:'twister',name:'Twister',sub:'draaien en stijgen',
 params:[{id:'alpha',label:'graden per getal',min:0.1,max:180,step:0.001,value:3.6,presets:[[1,'1°'],[3.6,'1 %'],[12,'12° (mod 30)'],[60,'60° (mod 6)'],[137.5078,'gulden hoek']]},
         {id:'n',label:'getallen',min:1000,max:20000,step:500,value:8000},{id:'comp',label:'samengestelde getallen tonen',type:'check',value:false},{id:'sweep',label:'hoek langzaam laten draaien',type:'check',value:false}],
 text:'<p>Getal n draait <b>n · α graden</b> rond de as en stijgt één stapje. De straal groeit mee, zodat een trechter ontstaat. Alleen priemen krijgen een stip; tweelingen zijn goud.</p><p>Bij 1 procent van een cirkel per getal (3,6°) staan de priemen op 40 spaken: precies de resten modulo 100 die geen 2 of 5 delen. Bij 12° zijn het er 8 (modulo 30), bij 60° 2 (6k ± 1). De gulden hoek verspreidt alles.</p>',
 cam:[0,60,170],build:function(p){var N=p.n|0,a=p.alpha*Math.PI/180,h=110/N,pos=[],col=[],lab=[],cp=[],cc=[];
  for(var n=2;n<=N;n++){var r=8+52*n/N,t=n*a,x=r*Math.cos(t),z=r*Math.sin(t),y=-55+n*h;
    if(isP[n]){pos.push(x,y,z);pushC(col,(isP[n+2]||isP[n-2])?C['--s2']:C['--s1']);lab.push(n);}else if(p.comp){cp.push(x,y,z);pushC(cc,C['--faint']);}}
  var g=new THREE.Group();g.add(points(pos,col,1.5,{labels:lab}));if(p.comp)g.add(points(cp,cc,0.8,{opacity:0.5}));
  g.userData.update=function(p2,dt){if(!p2.sweep)return false;p2.alpha=(p2.alpha+dt*0.25)%180;return true;};return g;},
 info:function(n,p){return n+' · hoek '+nl((n*p.alpha)%360,1)+'° · rest mod '+nl(360/p.alpha,1);}},
{id:'cilinder',name:'Priemcilinder',sub:'m getallen per ronde',
 params:[{id:'m',label:'getallen per ronde (m)',min:2,max:72,step:1,value:30,presets:[[6,'6'],[10,'10'],[30,'30'],[44,'44'],[60,'60']]},{id:'comp',label:'samengestelde getallen tonen',type:'check',value:true}],
 text:'<p>Wikkel de getallenlijn om een cilinder met <b>m getallen per ronde</b>. Elke kolom is een restklasse modulo m.</p><p>Priemen staan alleen in de kolommen die geen deler met m delen: φ(m) stuks, 8 voor m = 30. Volgens Dirichlet krijgt elke toegestane kolom op den duur evenveel priemen. Bij een priem m blijft één kolom leeg, op m zelf na.</p>',
 cam:[0,30,150],build:function(p){var m=p.m|0,rows=Math.max(60,Math.floor(12000/m)),R=Math.max(12,m*0.9),dz=110/rows,pos=[],col=[],lab=[],cp=[],cc=[];
  for(var n=1;n<m*rows;n++){var t=2*Math.PI*(n%m)/m,y=-55+Math.floor(n/m)*dz,x=R*Math.cos(t),z=R*Math.sin(t);
    if(isP[n]){pos.push(x,y,z);pushC(col,C['--s1']);lab.push(n);}else if(p.comp){cp.push(x,y,z);pushC(cc,C['--faint']);}}
  var g=new THREE.Group();g.add(points(pos,col,1.7,{labels:lab}));if(p.comp)g.add(points(cp,cc,0.9,{opacity:0.45}));return g;},
 info:function(n,p){return n+' · rest '+(n%p.m)+' mod '+p.m;}},
{id:'kelk',name:'Sacks-kelk',sub:'de Sacks-spiraal als kegel',
 params:[{id:'n',label:'getallen',min:2000,max:60000,step:1000,value:30000},{id:'lift',label:'hoogte',min:0,max:2,step:0.05,value:1}],
 text:'<p>De Sacks-spiraal zet n op straal √n en hoek 2π√n, zodat de kwadraten op één lijn liggen. Hier krijgt elk getal ook <b>hoogte √n</b>: de spiraal wordt een kegel.</p><p>Priemen vormen krommen die als naden over de kegel lopen. Elke naad is een kwadratische veelterm; de felste is Eulers n² + n + 41. Op hoogte 0 is het gewoon de vlakke spiraal.</p>',
 cam:[0,120,120],build:function(p){var N=p.n|0,s=55/Math.sqrt(N),pos=[],col=[],lab=[];
  for(var n=2;n<=N;n++){if(!isP[n])continue;var r=Math.sqrt(n),t=2*Math.PI*r;pos.push(s*r*Math.cos(t),-30+p.lift*s*r,s*r*Math.sin(t));pushC(col,(isP[n+2]||isP[n-2])?C['--s2']:C['--s1']);lab.push(n);}
  return points(pos,col,1.1,{labels:lab});},info:function(n){return n+' · √n = '+nl(Math.sqrt(n),2);}},
{id:'delers',name:'Delersstad',sub:'Ulam-spiraal met torens',
 params:[{id:'side',label:'zijde van het raster',min:21,max:121,step:2,value:81},{id:'hk',label:'torenhoogte',min:0.2,max:3,step:0.1,value:1}],
 text:'<p>De Ulam-spiraal, met op elk getal een <b>toren zo hoog als zijn aantal delers</b>. Priemen hebben er precies 2: zij zijn de vlakke blauwe tegels tussen de torens.</p><p>De hoogste torens staan op getallen met veel kleine factoren; bij 81 × 81 is dat 5040, met 60 delers. De diagonalen van Ulam zijn hier lage straten door de stad.</p>',
 cam:[70,80,90],build:function(p){var S=p.side|0,N=S*S,g=new THREE.Group(),geo=new THREE.BoxGeometry(0.92,1,0.92),mat=new THREE.MeshLambertMaterial(),mesh=new THREE.InstancedMesh(geo,mat,N),M=new THREE.Matrix4(),x=0,y=0,dx=1,dy=0,seg=1,steps=0,turns=0,lab=new Array(N),sc=90/S,maxd=1;
  for(var n=1;n<=N;n++)maxd=Math.max(maxd,divisors(n));
  for(n=1;n<=N;n++){var d=divisors(n),h=Math.max(0.3,d*p.hk);M.makeScale(sc,h*sc*0.6,sc);M.setPosition(x*sc,h*sc*0.3,y*sc);mesh.setMatrixAt(n-1,M);
    mesh.setColorAt(n-1,isP[n]?C['--s1']:n===1?C['--s2']:seqC(0.15+0.85*d/maxd).lerp(C['--faint'],0.25));lab[n-1]=n;
    x+=dx;y+=dy;steps++;if(steps===seg){steps=0;var t=dx;dx=-dy;dy=t;turns++;if(turns%2===0)seg++;}}
  mesh.instanceMatrix.needsUpdate=true;if(mesh.instanceColor)mesh.instanceColor.needsUpdate=true;mesh.userData.labels=lab;g.add(mesh);
  g.add(new THREE.AmbientLight(0xffffff,0.62));var dl=new THREE.DirectionalLight(0xffffff,0.55);dl.position.set(40,90,60);g.add(dl);return g;},
 info:function(n){return n+' · '+divisors(n)+' delers'+(isP[n]?' · priem':'');}},
{id:'gauss',name:'Gaussische kom',sub:'priemen in ℤ[i]',
 params:[{id:'R',label:'straal',min:10,max:90,step:1,value:55},{id:'lift',label:'kromming',min:0,max:1.5,step:0.05,value:0.7}],
 text:'<p>Gaussische priemen a + bi liggen in het vlak. Hier staat elk punt op <b>hoogte a² + b²</b>, zijn norm, zodat ze op een kom liggen.</p><p>Op de assen staan alleen de gewone priemen 3, 7, 11, … (≡ 3 mod 4); de priemen ≡ 1 mod 4 splitsen in twee Gaussische priemen en verschijnen als acht spiegelbeelden. Goud: de gewone priemen ≡ 3 (mod 4) op de assen.</p>',
 cam:[0,80,110],build:function(p){var R=p.R|0,s=55/R,pos=[],col=[],lab=[];
  for(var a=-R;a<=R;a++)for(var b=-R;b<=R;b++){var nn=a*a+b*b;if(nn>R*R||nn<2)continue;var gp=false;
    if(a!==0&&b!==0)gp=nn<=NMAX&&isP[nn]===1;else{var v=Math.abs(a+b);gp=isP[v]===1&&v%4===3;}
    if(!gp)continue;pos.push(a*s,-30+p.lift*70*nn/(R*R),b*s);pushC(col,(a===0||b===0)?C['--s2']:C['--s1']);lab.push([a,b]);}
  return points(pos,col,1.6,{labels:lab});},
 info:function(l){var a=l[0],b=l[1];return a+(b<0?' − ':' + ')+Math.abs(b)+'i · norm '+(a*a+b*b);}},
{id:'kubus',name:'Gatenkubus',sub:'drie gaten na elkaar',
 params:[{id:'pmax',label:'priemen tot',min:100000,max:2000000,step:100000,value:1000000},{id:'gmax',label:'grootste gat',min:12,max:60,step:2,value:36}],
 text:'<p>Elke priem p geeft een punt met als coördinaten <b>de drie volgende gaten</b> (g₁, g₂, g₃), met een klein beetje ruis zodat gelijke punten een wolk worden.</p><p>De kubus is grotendeels leeg. Twee opeenvolgende gaten die allebei ≡ 2 of allebei ≡ 4 (mod 6) zijn, kunnen niet: dan zou een van de getallen deelbaar zijn door 3. Wat overblijft is een kristalrooster van toegestane hokjes.</p>',
 cam:[90,70,110],build:function(p){var gm=p.gmax|0,s=90/gm,pos=[],col=[],lab=[],cnt=0;
  for(var i=2;i<PR.length-3&&PR[i]<=p.pmax;i++){var a=PR[i+1]-PR[i],b=PR[i+2]-PR[i+1],c=PR[i+3]-PR[i+2];if(a>gm||b>gm||c>gm)continue;
    var j=function(){return (Math.random()-0.5)*0.9;};pos.push((a+j())*s-45,(b+j())*s-45,(c+j())*s-45);pushC(col,seqC(Math.min(1,(a+b+c)/(1.6*gm))));lab.push([PR[i],a,b,c]);cnt++;}
  var g=new THREE.Group();g.add(points(pos,col,0.55,{labels:lab,opacity:0.55}));
  var ax=[-45,-45,-45,45,-45,-45,-45,-45,-45,-45,45,-45,-45,-45,-45,-45,-45,45],tk=[];for(var t=6;t<=gm;t+=6){var q=t*s-45;tk.push(q,-45,-45,q,-47,-45,-45,q,-45,-47,q,-45,-45,-45,q,-45,-47,q);}g.add(lines(ax.concat(tk),C['--ink2'],0.9));return g;},
 info:function(l){return 'na '+nl(l[0])+': gaten '+l[1]+', '+l[2]+', '+l[3];}},
{id:'zeef',name:'Zeeftoren',sub:'Eratosthenes in lagen',
 params:[{id:'cols',label:'getallen per rij',min:10,max:30,step:1,value:20},{id:'rows',label:'rijen',min:5,max:30,step:1,value:15}],
 text:'<p>Leg de getallen 2 tot en met 301 in een raster. Op elke laag zeeft één priem: <b>2, 3, 5, 7, 11, 13, 17</b> van onder naar boven. Een blokje betekent: deze priem deelt dit getal.</p><p>Samengestelde getallen krijgen een stapel. Een priem tot 17 krijgt alleen een blokje in zijn eigen laag; een priem boven 17 blijft leeg en draagt een gouden lampje. Na laag 17 is alles tot 361 = 19² gezeefd.</p>',
 cam:[60,90,110],build:function(p){var W=p.cols|0,H=p.rows|0,N=W*H+1,L=[2,3,5,7,11,13,17],g=new THREE.Group(),sc=80/Math.max(W,H),geo=new THREE.BoxGeometry(sc*0.86,sc*0.5,sc*0.86),list=[],lab=[];
  for(var n=2;n<=N;n++)for(var k=0;k<L.length;k++)if(n%L[k]===0)list.push([n,k]);
  var mat=new THREE.MeshLambertMaterial(),mesh=new THREE.InstancedMesh(geo,mat,list.length),M=new THREE.Matrix4();
  list.forEach(function(e,i){var n=e[0],x=((n-2)%W-W/2)*sc,z=(Math.floor((n-2)/W)-H/2)*sc;M.makeTranslation(x,-25+e[1]*sc*0.62,z);mesh.setMatrixAt(i,M);mesh.setColorAt(i,isP[n]?C['--s1']:seqC(e[1]/6).lerp(C['--faint'],0.2));lab.push([n,L[e[1]]]);});
  mesh.instanceMatrix.needsUpdate=true;if(mesh.instanceColor)mesh.instanceColor.needsUpdate=true;mesh.userData.labels=lab;g.add(mesh);
  var pos=[],col=[],pl=[];for(n=2;n<=N;n++)if(isP[n]&&n>17){pos.push(((n-2)%W-W/2)*sc,-25+7*sc*0.62,(Math.floor((n-2)/W)-H/2)*sc);pushC(col,C['--s2']);pl.push([n,0]);}
  g.add(points(pos,col,sc*0.7,{labels:pl}));g.add(new THREE.AmbientLight(0xffffff,0.62));var dl=new THREE.DirectionalLight(0xffffff,0.55);dl.position.set(40,90,60);g.add(dl);return g;},
 info:function(l){return l[1]?l[0]+' is deelbaar door '+l[1]:l[0]+' is priem';}},
{id:'bol',name:'Priembol',sub:'getallen op een bol',
 params:[{id:'n',label:'getallen',min:1000,max:30000,step:500,value:12000},{id:'ang',label:'hoek per getal',min:100,max:180,step:0.0001,value:137.5078,presets:[[137.5078,'gulden hoek'],[120,'120°'],[144,'144°'],[180,'180°']]}],
 text:'<p>Leg de getallen 1 tot N in een spiraal over een bol, van pool tot pool, telkens <b>een vaste hoek</b> verder. Met de gulden hoek liggen alle getallen gelijkmatig verdeeld.</p><p>De priemen niet: ze zitten op armen die met de hoek mee draaien, omdat ze de even getallen en drievouden overslaan. Een rationale hoek zoals 120° of 144° geeft rechte meridianen.</p>',
 cam:[0,40,140],build:function(p){var N=p.n|0,a=p.ang*Math.PI/180,pos=[],col=[],lab=[];
  for(var n=1;n<=N;n++){if(!isP[n])continue;var z=1-2*(n-0.5)/N,r=Math.sqrt(1-z*z),t=n*a;pos.push(50*r*Math.cos(t),50*z,50*r*Math.sin(t));pushC(col,(isP[n+2]||isP[n-2])?C['--s2']:C['--s1']);lab.push(n);}
  return points(pos,col,1.3,{labels:lab});},info:function(n){return String(n);}},
{id:'goldbach',name:'Goldbach-komeet',sub:'en waarom hij banden heeft',
 params:[{id:'n',label:'even getallen tot',min:2000,max:30000,step:1000,value:16000},{id:'flat',label:'deel door de factor S(n)',type:'check',value:false}],
 text:'<p>Voor elk even getal 2n: hoeveel manieren zijn er om het als som van twee priemen te schrijven? Vooraan zie je de bekende komeet, in banden. De diepte is de factor <b>S(n) = ∏ (p − 1)/(p − 2)</b> over de oneven priemen die n delen.</p><p>Draai de komeet: elke band ligt op zijn eigen diepte. Vink "deel door S(n)" aan en alle banden vallen samen tot één dunne staart. Dat is de voorspelling van Hardy en Littlewood.</p>',
 cam:[-20,30,150],build:function(p){var M=p.n|0,pr=PR.filter(function(q){return q<=M;}),pos=[],col=[],lab=[],cnt=new Uint32Array(M+1),i,j;
  for(i=0;i<pr.length;i++)for(j=i;j<pr.length&&pr[i]+pr[j]<=M;j++)cnt[pr[i]+pr[j]]++;
  var ymax=0,rows=[];for(var e=6;e<=M;e+=2){var n=e/2,S=1,m=n;while(m%2===0)m/=2;for(var q=3;q*q<=m;q+=2)if(m%q===0){S*=(q-1)/(q-2);while(m%q===0)m/=q;}if(m>1)S*=(m-1)/(m-2);var y=p.flat?cnt[e]/S:cnt[e];ymax=Math.max(ymax,y);rows.push([e,y,S,cnt[e]]);}
  rows.forEach(function(r){pos.push(-55+110*r[0]/M,-40+80*r[1]/ymax,(Math.min(r[2],4)-1)*25-30);pushC(col,seqC(Math.min(1,(r[2]-1)/2.2)));lab.push(r);});
  return points(pos,col,0.9,{labels:lab});},info:function(r){return r[0]+' = p + q op '+r[3]+' manieren · S = '+nl(r[2],3);}},
{id:'helix',name:'Dubbele helix',sub:'6k − 1 en 6k + 1',
 params:[{id:'k',label:'treden',min:50,max:600,step:10,value:240},{id:'turn',label:'graden per trede',min:5,max:60,step:1,value:18}],
 text:'<p>Elke priem boven 3 is 6k − 1 of 6k + 1. Dat zijn de <b>twee strengen</b> van deze helix: links 5, 11, 17, …, rechts 7, 13, 19, …. Priemen zijn blauwe bollen, samengestelde getallen kleine grijze.</p><p>Een gouden sport verbindt de twee strengen waar 6k − 1 en 6k + 1 allebei priem zijn: een priemtweeling. Ze worden zeldzamer naar boven, maar volgens het vermoeden houden ze nooit op.</p>',
 cam:[90,20,110],build:function(p){var K=p.k|0,a=p.turn*Math.PI/180,dz=120/K,R=22,pos=[],col=[],lab=[],cp=[],cc=[],rung=[],back=[];
  for(var k=1;k<=K;k++){var t=k*a,y=-60+k*dz,A=[R*Math.cos(t),y,R*Math.sin(t)],B=[R*Math.cos(t+Math.PI),y,R*Math.sin(t+Math.PI)],m=6*k-1,n=6*k+1;
    [[A,m],[B,n]].forEach(function(e){if(isP[e[1]]){pos.push(e[0][0],e[0][1],e[0][2]);pushC(col,C['--s1']);lab.push(e[1]);}else{cp.push(e[0][0],e[0][1],e[0][2]);pushC(cc,C['--faint']);}});
    if(isP[m]&&isP[n])rung.push(A[0],A[1],A[2],B[0],B[1],B[2]);
    if(k>1){var t0=(k-1)*a,y0=y-dz;back.push(R*Math.cos(t0),y0,R*Math.sin(t0),A[0],A[1],A[2],R*Math.cos(t0+Math.PI),y0,R*Math.sin(t0+Math.PI),B[0],B[1],B[2]);}}
  var g=new THREE.Group();g.add(lines(back,C['--ink3'],0.6));g.add(lines(rung,C['--s2'],1));g.add(points(pos,col,2.6,{labels:lab}));g.add(points(cp,cc,1.2,{opacity:0.6}));return g;},
 info:function(n){return n+' = 6·'+Math.round(n/6)+(n%6===5?' − 1':' + 1')+((isP[n+2]&&n%6===5)||(isP[n-2]&&n%6===1)?' · tweeling':'');}}
];

function gcd(a,b){while(b){var t=a%b;a=b;b=t;}return a;}
var GA=137.50776*Math.PI/180;
function ring(pos,cx,cy,cz,r,seg){for(var i=0;i<seg;i++){var a=2*Math.PI*i/seg,b=2*Math.PI*(i+1)/seg;pos.push(cx+r*Math.cos(a),cy,cz+r*Math.sin(a),cx+r*Math.cos(b),cy,cz+r*Math.sin(b));}}
var H=[
{id:'bundel',name:'Helixbundel',sub:'één streng per restklasse',
 params:[{id:'m',label:'modulus m',min:6,max:210,step:6,value:30,presets:[[6,'6'],[30,'30'],[42,'42'],[210,'210']]},{id:'twist',label:'draaiing per laag (graden)',min:0,max:20,step:0.5,value:4},{id:'comp',label:'samengestelde getallen tonen',type:'check',value:true}],
 text:'<p>Elke restklasse modulo m die priemen kan bevatten, krijgt <b>een eigen streng</b>: 2 strengen voor m = 6, 8 voor 30, 48 voor 210. Laag k bevat de getallen km tot (k+1)m, en elke laag draait een paar graden verder, zodat de strengen om elkaar heen winden.</p><p>Gouden sporten verbinden tweelingen. Bij m = 30 zitten ze altijd tussen dezelfde drie paren strengen: 11–13, 17–19 en 29–31.</p>',
 cam:[0,40,150],build:function(p){var m=p.m|0,cls=[],i;for(i=1;i<m;i++)if(gcd(i,m)===1)cls.push(i);var rows=Math.max(80,Math.floor(14000/m)),R=Math.min(48,10+cls.length*1.2),dz=110/rows,tw=p.twist*Math.PI/180,idx={};cls.forEach(function(c,j){idx[c]=j;});
  var pos=[],col=[],lab=[],cp=[],cc=[],rung=[],guide=[];function P3(n){var k=Math.floor(n/m),a=2*Math.PI*idx[n%m]/cls.length+k*tw;return [R*Math.cos(a),-55+k*dz,R*Math.sin(a)];}
  for(var n=7;n<m*rows;n++){if(idx[n%m]===undefined)continue;var q=P3(n);if(isP[n]){pos.push(q[0],q[1],q[2]);pushC(col,C['--s1']);lab.push(n);if(isP[n+2]&&idx[(n+2)%m]!==undefined){var q2=P3(n+2);rung.push(q[0],q[1],q[2],q2[0],q2[1],q2[2]);}}else if(p.comp){cp.push(q[0],q[1],q[2]);pushC(cc,C['--faint']);}
    if(n+m<m*rows){var q3=P3(n+m);guide.push(q[0],q[1],q[2],q3[0],q3[1],q3[2]);}}
  var g=new THREE.Group();g.add(lines(guide,C['--ink3'],0.25));g.add(lines(rung,C['--s2'],1));g.add(points(pos,col,1.8,{labels:lab}));if(p.comp)g.add(points(cp,cc,0.9,{opacity:0.5}));return g;},
 info:function(n,p){return n+' · streng '+(n%p.m)+' mod '+p.m;}},
{id:'kegelhelix',name:'Kegelhelix',sub:'6k ± 1 op een kegel',
 params:[{id:'k',label:'treden',min:60,max:800,step:10,value:300},{id:'open',label:'opening van de kegel',min:0,max:1,step:0.05,value:0.85},{id:'turn',label:'graden per trede',min:4,max:45,step:1,value:15}],
 text:'<p>De dubbele helix van 6k − 1 en 6k + 1, maar <b>op een kegel</b>: onderaan smal, bovenaan wijd. Zo houden de hogere treden ruimte, ook al worden priemen daar zeldzamer.</p><p>Gouden sporten zijn tweelingen. Zet de opening op 0 voor de gewone cilinderhelix, of op 1 voor een spitse punt.</p>',
 cam:[100,40,110],build:function(p){var K=p.k|0,a=p.turn*Math.PI/180,dz=120/K,pos=[],col=[],lab=[],cp=[],cc=[],rung=[],back=[],prev=null;
  for(var k=1;k<=K;k++){var R=40*((1-p.open)+p.open*k/K),t=k*a,y=-60+k*dz,A=[R*Math.cos(t),y,R*Math.sin(t)],B=[-A[0],y,-A[2]],m=6*k-1,n=6*k+1;
    [[A,m],[B,n]].forEach(function(e){if(isP[e[1]]){pos.push(e[0][0],e[0][1],e[0][2]);pushC(col,C['--s1']);lab.push(e[1]);}else{cp.push(e[0][0],e[0][1],e[0][2]);pushC(cc,C['--faint']);}});
    if(isP[m]&&isP[n])rung.push(A[0],A[1],A[2],B[0],B[1],B[2]);if(prev)back.push(prev[0][0],prev[0][1],prev[0][2],A[0],A[1],A[2],prev[1][0],prev[1][1],prev[1][2],B[0],B[1],B[2]);prev=[A,B];}
  var g=new THREE.Group();g.add(lines(back,C['--ink3'],0.55));g.add(lines(rung,C['--s2'],1));g.add(points(pos,col,2.2,{labels:lab}));g.add(points(cp,cc,1.1,{opacity:0.6}));return g;},
 info:function(n){return n+' = 6·'+Math.round(n/6)+(n%6===5?' − 1':' + 1');}},
{id:'drie',name:'Tweeling, neef en sexy',sub:'drie soorten sporten',
 params:[{id:'k',label:'treden',min:50,max:500,step:10,value:200},{id:'tw',label:'tweelingen (p, p + 2)',type:'check',value:true},{id:'ne',label:'neven (p, p + 4)',type:'check',value:true},{id:'se',label:'sexy paren (p, p + 6)',type:'check',value:true}],
 text:'<p>Dezelfde twee strengen 6k − 1 en 6k + 1, met drie soorten verbindingen. <b>Tweelingen</b> (goud) liggen dwars op dezelfde trede. <b>Neven</b> (groen) lopen schuin naar de andere streng één trede hoger: 6k + 1 en 6k + 5. <b>Sexy paren</b> (blauw) lopen langs één streng naar de volgende trede.</p><p>Volgens Hardy en Littlewood zijn er evenveel neven als tweelingen, en twee keer zoveel sexy paren. In de standaardweergave, tot 1201, zijn het er 40, 43 en 85.</p>',
 cam:[95,25,105],build:function(p){var K=p.k|0,a=18*Math.PI/180,dz=120/K,R=24,pos=[],col=[],lab=[],tw=[],ne=[],se=[],back=[];
  function A(k){var t=k*a;return [R*Math.cos(t),-60+k*dz,R*Math.sin(t)];}function B(k){var t=k*a+Math.PI;return [R*Math.cos(t),-60+k*dz,R*Math.sin(t)];}
  for(var k=1;k<=K;k++){var m=6*k-1,n=6*k+1,a1=A(k),b1=B(k);if(isP[m]){pos.push(a1[0],a1[1],a1[2]);pushC(col,C['--s1']);lab.push(m);}if(isP[n]){pos.push(b1[0],b1[1],b1[2]);pushC(col,C['--s1']);lab.push(n);}
    if(k<K){var a2=A(k+1),b2=B(k+1);back.push.apply(back,a1.concat(a2,b1,b2));if(p.ne&&isP[n]&&isP[n+4])ne.push.apply(ne,b1.concat(a2));if(p.se){if(isP[m]&&isP[m+6])se.push.apply(se,a1.concat(a2));if(isP[n]&&isP[n+6])se.push.apply(se,b1.concat(b2));}}
    if(p.tw&&isP[m]&&isP[n])tw.push.apply(tw,a1.concat(b1));}
  var g=new THREE.Group();g.add(lines(back,C['--ink3'],0.3));g.add(lines(se,C['--s1'],0.9));g.add(lines(ne,C['--s3'],1));g.add(lines(tw,C['--s2'],1));g.add(points(pos,col,2.2,{labels:lab}));return g;},
 info:function(n){var t=[];if(isP[n+2]||isP[n-2])t.push('tweeling');if(isP[n+4]||isP[n-4])t.push('neef');if(isP[n+6]||isP[n-6])t.push('sexy');return n+(t.length?' · '+t.join(', '):'');}},
{id:'super',name:'Superhelix',sub:'een helix om een helix',
 params:[{id:'a',label:'getallen per kleine ronde',min:2,max:30,step:1,value:6,presets:[[6,'6'],[10,'10'],[30,'30']]},{id:'b',label:'getallen per grote ronde',min:60,max:1200,step:10,value:420},{id:'n',label:'getallen',min:1000,max:12000,step:500,value:5000}],
 text:'<p>De getallen lopen in een <b>kleine cirkel van a getallen</b>, en die cirkel schuift zelf langs een grote helix, zoals een telefoonsnoer of opgerold DNA.</p><p>Bij a = 6 liggen alle priemen boven 3 op twee strepen langs het snoer (6k ± 1). Bij a = 30 zijn het er acht, bij a = 10 vier. Elke streep is een restklasse, opgewonden tot een helix om een helix.</p>',
 cam:[0,50,160],build:function(p){var a=p.a|0,b=p.b|0,N=p.n|0,R=40,r=Math.min(9,2+a*0.25),dz=110/N,pos=[],col=[],lab=[],cp=[],cc=[];
  for(var n=1;n<=N;n++){var u=2*Math.PI*n/b,v=2*Math.PI*n/a,cx=R*Math.cos(u),cz=R*Math.sin(u),y=-55+n*dz,rx=Math.cos(u),rz=Math.sin(u),x=cx+r*Math.cos(v)*rx,z=cz+r*Math.cos(v)*rz,yy=y+r*Math.sin(v);
    if(isP[n]){pos.push(x,yy,z);pushC(col,(isP[n+2]||isP[n-2])?C['--s2']:C['--s1']);lab.push(n);}else{cp.push(x,yy,z);pushC(cc,C['--faint']);}}
  var g=new THREE.Group();g.add(points(cp,cc,0.7,{opacity:0.45}));g.add(points(pos,col,1.4,{labels:lab}));return g;},
 info:function(n,p){return n+' · rest '+(n%p.a)+' mod '+p.a;}},
{id:'gatenkegel',name:'Gatenkegel',sub:'elk gat als straal',
 params:[{id:'pmax',label:'priemen tot',min:10000,max:300000,step:10000,value:100000},{id:'ang',label:'hoek per priem',min:1,max:180,step:0.0001,value:137.5078,presets:[[137.5078,'gulden hoek'],[90,'90°'],[60,'60°']]}],
 text:'<p>Elke priem p krijgt hoogte p en ligt op een afstand van de as die gelijk is aan <b>het gat tot de volgende priem</b>. De doorschijnende ringen tekenen een kegel met straal ln p: de gemiddelde gatlengte volgens de priemgetalstelling.</p><p>De wolk vult de kegel zoals Cramérs toevalsmodel voorspelt: de meeste gaten zitten binnen de ring, maar enkele steken ver uit. Tot 100.000 is het grootste gat 72, na 31.397; tot 300.000 is het 86, na 155.921.</p>',
 cam:[110,30,110],build:function(p){var pos=[],col=[],lab=[],rings=[],ang=p.ang*Math.PI/180,k=1.2,hs=110/p.pmax;
  for(var i=1;i<PR.length-1&&PR[i]<=p.pmax;i++){var q=PR[i],g=PR[i+1]-q,t=i*ang,r=g*k;pos.push(r*Math.cos(t),-55+q*hs,r*Math.sin(t));pushC(col,seqC(Math.min(1,g/Math.log(q)/3)));lab.push([q,g]);}
  for(var j=1;j<=12;j++){var x=p.pmax*j/12;ring(rings,0,-55+x*hs,0,Math.log(x)*k,64);}
  var g=new THREE.Group();g.add(lines(rings,C['--s2'],0.55));g.add(points(pos,col,0.9,{labels:lab,opacity:0.8}));return g;},
 info:function(l){return 'na '+nl(l[0])+' komt een gat van '+l[1]+' (ln p = '+nl(Math.log(l[0]),1)+')';}},
{id:'gbkegel',name:'Goldbach-kegel',sub:'alle paren p + q = 2n',
 params:[{id:'n',label:'even getallen tot',min:500,max:3600,step:100,value:1800}],
 text:'<p>Op hoogte n liggen alle manieren om 2n te schrijven als p + q. Elk paar ligt symmetrisch rond n: <b>p = n − d en q = n + d</b>. De afstand d is de straal, zodat elk even getal een ring van punten krijgt binnen een kegel met straal n.</p><p>Zou het vermoeden van Goldbach ergens falen, dan was dat een lege laag. Er is er geen: de kegel wordt naar boven alleen voller. Gouden punten zijn paren van twee tweelingpriemen.</p>',
 cam:[100,60,110],build:function(p){var M=p.n|0,pos=[],col=[],lab=[],dz=110/M,s=50/M;
  for(var n=3;n<=M;n++){for(var d=0;d<=n-2;d++){var a=n-d,b=n+d;if(!isP[a]||!isP[b])continue;var t=d*GA;pos.push(s*2*d*Math.cos(t)*0.5,-55+n*dz,s*2*d*Math.sin(t)*0.5);pushC(col,((isP[a+2]||isP[a-2])&&(isP[b+2]||isP[b-2]))?C['--s2']:seqC(0.3+0.7*d/n));lab.push([2*n,a,b]);}}
  return points(pos,col,0.8,{labels:lab,opacity:0.85});},info:function(l){return l[0]+' = '+l[1]+' + '+l[2];}},
{id:'ulamkegel',name:'Ulam-kegel',sub:'de vierkante spiraal opgerold',
 params:[{id:'side',label:'zijde van de spiraal',min:41,max:301,step:2,value:161},{id:'comp',label:'samengestelde getallen tonen',type:'check',value:false}],
 text:'<p>De Ulam-spiraal heeft vierkante ringen. Hier wordt <b>elke ring een cirkel op hoogte k</b>, met straal k, zodat de spiraal een kegel wordt. Een getal houdt zijn hoek uit de vierkante spiraal.</p><p>De beroemde diagonalen van Ulam worden rechte lijnen die schuin over de kegel omhoog lopen. Elke diagonaal is een kwadratische veelterm zoals 4k² − 2k + 41; de rijke zie je als dichte ribben.</p>',
 cam:[0,110,110],build:function(p){var S=p.side|0,N=S*S,x=0,y=0,dx=1,dy=0,seg=1,steps=0,turns=0,K=(S-1)/2,sc=55/K,pos=[],col=[],lab=[],cp=[],cc=[];
  for(var n=1;n<=N;n++){var k=Math.max(Math.abs(x),Math.abs(y));if(k>0){var t=Math.atan2(y,x),X=sc*k*Math.cos(t),Z=-sc*k*Math.sin(t),Y=-40+k*sc*1.4;
      if(isP[n]){pos.push(X,Y,Z);pushC(col,C['--s1']);lab.push(n);}else if(p.comp){cp.push(X,Y,Z);pushC(cc,C['--faint']);}}
    x+=dx;y+=dy;steps++;if(steps===seg){steps=0;var tt=dx;dx=-dy;dy=tt;turns++;if(turns%2===0)seg++;}}
  var g=new THREE.Group();if(p.comp)g.add(points(cp,cc,0.6,{opacity:0.4}));g.add(points(pos,col,1.0,{labels:lab}));return g;},
 info:function(n){return String(n);}},
{id:'restkegel',name:'Restklassenkegel',sub:'elke modulus een ring',
 params:[{id:'mmax',label:'grootste modulus',min:8,max:48,step:1,value:30},{id:'x',label:'priemen tot',min:10000,max:2000000,step:10000,value:1000000}],
 text:'<p>Op hoogte m ligt een ring met <b>m vakjes, één per rest modulo m</b>. Elke bol is zo groot als het aantal priemen tot x in die rest. Omdat de ringen meegroeien met m, vormt het geheel een kegel.</p><p>Vakjes die een deler met m delen, blijven leeg (op de priem zelf na). Alle andere bollen zijn bijna even groot: de stelling van Dirichlet. Goud is iets boven het gemiddelde, blauw eronder: de kleine verschillen zijn de Chebyshev-voorkeur. Wijs een bol aan voor de telling.</p>',
 cam:[0,70,130],build:function(p){var MM=p.mmax|0,list=[],m,r,i;
  for(m=2;m<=MM;m++){var cnt=new Float64Array(m),tot=0;for(i=0;i<PR.length&&PR[i]<=p.x;i++){cnt[PR[i]%m]++;tot++;}var phi=0;for(r=0;r<m;r++)if(gcd(r,m)===1)phi++;
    for(r=0;r<m;r++){var rel=cnt[r]/(tot/phi);list.push([m,r,cnt[r],rel]);}}
  var g=new THREE.Group(),geo=new THREE.SphereGeometry(1,10,8),mat=new THREE.MeshLambertMaterial(),mesh=new THREE.InstancedMesh(geo,mat,list.length),M4=new THREE.Matrix4(),lab=[];
  list.forEach(function(e,j){var m=e[0],R=1.25*m,t=2*Math.PI*e[1]/m,sz=e[3]>0.01?Math.min(1.9,0.4+1.2*Math.sqrt(e[3])):0.22;M4.makeScale(sz,sz,sz);M4.setPosition(R*Math.cos(t),-55+m*110/MM,R*Math.sin(t));mesh.setMatrixAt(j,M4);
    mesh.setColorAt(j,e[3]>0.01?(e[3]>1.004?C['--s2'].clone():C['--s1'].clone()):C['--faint'].clone());lab.push(e);});
  mesh.instanceMatrix.needsUpdate=true;if(mesh.instanceColor)mesh.instanceColor.needsUpdate=true;mesh.userData.labels=lab;g.add(mesh);
  g.add(new THREE.AmbientLight(0xffffff,0.6));var dl=new THREE.DirectionalLight(0xffffff,0.6);dl.position.set(40,90,60);g.add(dl);return g;},
 info:function(e){return 'mod '+e[0]+', rest '+e[1]+': '+nl(e[2])+' priemen'+(e[3]>0.01?' ('+nl(100*e[3],2)+'% van gemiddeld)':'');}},
{id:'trap',name:'Wenteltrap',sub:'het gat bepaalt de draai',
 params:[{id:'n',label:'aantal priemen',min:200,max:5000,step:100,value:1500},{id:'deg',label:'graden per eenheid gat',min:0.5,max:30,step:0.5,value:6}],
 text:'<p>Elke priem is een trede. De trap stijgt één trede per priem en <b>draait zoveel graden als het gat</b> tot de volgende priem. Na een tweeling draait hij nauwelijks, na een groot gat maakt hij een zwaai.</p><p>Omdat de gaten gemiddeld groeien als ln p, draait de trap naar boven steeds sneller: onderaan een rustige wenteltrap, bovenaan een wervelwind. De kleur van een trede is de grootte van het gat.</p>',
 cam:[90,40,110],build:function(p){var N=p.n|0,d=p.deg*Math.PI/180,dz=115/N,t=0,tread=[],rail=[],pos=[],col=[],lab=[],R0=6,R1=36,g=new THREE.Group();
  var tg=new THREE.BufferGeometry(),tp=[],tc=[];
  for(var i=0;i<N;i++){var q=PR[i],gp=PR[i+1]-q,y=-57+i*dz,c=seqC(Math.min(1,gp/30));tp.push(R0*Math.cos(t),y,R0*Math.sin(t),R1*Math.cos(t),y,R1*Math.sin(t));tc.push(c.r,c.g,c.b,c.r,c.g,c.b);
    rail.push(R1*Math.cos(t),y,R1*Math.sin(t));pos.push(R1*Math.cos(t),y,R1*Math.sin(t));pushC(col,c);lab.push([q,gp]);t+=gp*d;}
  tg.setAttribute('position',new THREE.Float32BufferAttribute(tp,3));tg.setAttribute('color',new THREE.Float32BufferAttribute(tc,3));
  g.add(new THREE.LineSegments(tg,new THREE.LineBasicMaterial({vertexColors:true,transparent:true,opacity:0.85})));g.add(polyline(rail,C['--ink3'],0.6));g.add(points(pos,col,1.3,{labels:lab}));return g;},
 info:function(l){return 'trede '+nl(l[0])+', gat '+l[1];}},
{id:'race',name:'Chebyshev-race',sub:'1 mod 4 tegen 3 mod 4',
 params:[{id:'x',label:'getallen tot',min:5000,max:120000,step:1000,value:30000},{id:'per',label:'getallen per ronde',min:200,max:5000,step:100,value:1000}],
 text:'<p>Twee strengen op dezelfde cilinder. Een priem staat op <b>de hoek van zijn waarde</b> en op een hoogte die meetelt hoeveel priemen er al in zijn klasse waren: blauw voor 3 mod 4, goud voor 1 mod 4. De streng die voorligt, staat hoger.</p><p>Blauw ligt bijna altijd voor: de Chebyshev-voorkeur. De sporten tonen de voorsprong. Pas bij <b>26.861</b> haalt goud heel even in; daarna weer bij 616.841. De lijnen liggen hier zo dicht op elkaar dat je moet inzoomen.</p>',
 cam:[90,20,110],build:function(p){var X=p.x|0,per=p.per|0,c1=0,c3=0,tot=0,i;for(i=0;i<PR.length&&PR[i]<=X;i++)tot++;var dz=110/(tot/2),R=40,pos=[],col=[],lab=[],rung=[],rc=[],next=per/2;
  for(i=1;i<PR.length&&PR[i]<=X;i++){var q=PR[i],t=2*Math.PI*q/per;if(q%4===1)c1++;else c3++;var h=-55+(q%4===1?c1:c3)*dz*1.0;pos.push(R*Math.cos(t),h,R*Math.sin(t));pushC(col,q%4===1?C['--s2']:C['--s1']);lab.push([q,c1,c3]);
    if(q>=next){var a=2*Math.PI*q/per,ri=R+3;rung.push(ri*Math.cos(a),-55+c1*dz,ri*Math.sin(a),ri*Math.cos(a),-55+c3*dz,ri*Math.sin(a));var cc=c1>c3?C['--s2']:C['--ink2'];rc.push(cc.r,cc.g,cc.b,cc.r,cc.g,cc.b);next+=per/2;}}
  var g=new THREE.Group(),rg=new THREE.BufferGeometry();rg.setAttribute('position',new THREE.Float32BufferAttribute(rung,3));rg.setAttribute('color',new THREE.Float32BufferAttribute(rc,3));
  g.add(new THREE.LineSegments(rg,new THREE.LineBasicMaterial({vertexColors:true})));g.add(points(pos,col,1.1,{labels:lab}));return g;},
 info:function(l){return nl(l[0])+' · 1 mod 4: '+nl(l[1])+' · 3 mod 4: '+nl(l[2])+' · voorsprong '+(l[2]-l[1]);}}
];
H.forEach(function(h){h.group=2;});V.forEach(function(v){if(!v.group)v.group=1;});V=V.concat(H);

function Omega(n){var c=0;for(var i=0;i<PR.length&&PR[i]*PR[i]<=n;i++){var q=PR[i];while(n%q===0){n/=q;c++;}}if(n>1)c++;return c;}
function factor(n){var f=[];for(var i=0;i<PR.length&&PR[i]*PR[i]<=n;i++){var q=PR[i];while(n%q===0){f.push(q);n/=q;}}if(n>1)f.push(n);return f.join(' · ');}
function rsTheta(t){return t/2*Math.log(t/(2*Math.PI))-t/2-Math.PI/8+1/(48*t)+7/(5760*t*t*t);}
function rsZ(t){var th=rsTheta(t),a=Math.sqrt(t/(2*Math.PI)),N=Math.floor(a),s=0;for(var n=1;n<=N;n++)s+=Math.cos(th-t*Math.log(n))/Math.sqrt(n);var p=a-N,cp=Math.cos(2*Math.PI*p);if(Math.abs(cp)<1e-7)cp=1e-7;
  var C0=Math.cos(2*Math.PI*(p*p-p-1/16))/cp;return 2*s+((N-1)%2===0?1:-1)*Math.pow(t/(2*Math.PI),-0.25)*C0;}
var H3=[
{id:'vier',name:'Viervoudige helix',sub:'eindcijfers 1, 3, 7, 9',
 params:[{id:'x',label:'priemen tot',min:500,max:8000,step:100,value:2500},{id:'twist',label:'draaiing per tiental (graden)',min:0,max:12,step:0.5,value:3},{id:'chords',label:'sprongen naar de volgende priem tonen',type:'check',value:true}],
 text:'<p>Elke priem boven 5 eindigt op 1, 3, 7 of 9: <b>vier strengen</b>. Het tiental bepaalt de hoogte. Dunne lijnen lopen door de helix van elke priem naar de volgende.</p><p>Gouden lijnen blijven op dezelfde streng: de volgende priem heeft hetzelfde eindcijfer. Dat gebeurt opvallend weinig: tot 10⁷ in zo’n 16 procent van de sprongen in plaats van 25: de voorkeur die Lemke Oliver en Soundararajan in 2016 vonden.</p>',
 cam:[90,30,110],build:function(p){var D={1:0,3:1,7:2,9:3},R=30,tw=p.twist*Math.PI/180,N=Math.floor(p.x/10),dz=110/N,pos=[],col=[],lab=[],same=[],other=[],guide=[];
  function P3(n){var k=Math.floor(n/10),a=D[n%10]*Math.PI/2+k*tw;return [R*Math.cos(a),-55+k*dz,R*Math.sin(a)];}
  var prev=null;for(var i=0;i<PR.length&&PR[i]<=p.x;i++){var q=PR[i];if(q<7)continue;var v=P3(q);pos.push(v[0],v[1],v[2]);pushC(col,C['--s1']);lab.push(q);
    if(prev&&p.chords){(prev[1]%10===q%10?same:other).push(prev[0][0],prev[0][1],prev[0][2],v[0],v[1],v[2]);}prev=[v,q];}
  for(var d in D){var pts=[];for(var k=0;k<=N;k+=1){var a=D[d]*Math.PI/2+k*tw;pts.push(R*Math.cos(a),-55+k*dz,R*Math.sin(a));}guide.push(pts);}
  var g=new THREE.Group();guide.forEach(function(pp){g.add(polyline(pp,C['--ink3'],0.35));});g.add(lines(other,C['--ink3'],0.35));g.add(lines(same,C['--s2'],1));g.add(points(pos,col,1.8,{labels:lab}));return g;},
 info:function(n){var i=PR.indexOf(n),nx=PR[i+1];return n+' → '+nx+(nx%10===n%10?' · zelfde eindcijfer':'');}},
{id:'race4',name:'Race van vier',sub:'wie leidt: 1, 3, 7 of 9?',
 params:[{id:'x',label:'getallen tot',min:5000,max:300000,step:5000,value:100000},{id:'per',label:'getallen per ronde',min:500,max:20000,step:500,value:5000}],
 text:'<p>Vier strengen naast elkaar, één per eindcijfer. Een priem staat op de hoek van zijn waarde en op een hoogte die telt <b>hoeveel priemen met hetzelfde eindcijfer</b> er al waren. De streng die voorligt, staat het hoogst.</p><p>Strengen 3 en 7 liggen bijna altijd voor op 1 en 9. Dat is de Chebyshev-voorkeur modulo 10: 3 en 7 zijn geen kwadraten modulo 10, en zulke klassen krijgen een kleine voorsprong. Zoom in op de top om het verschil te zien.</p>',
 cam:[80,40,110],build:function(p){var X=p.x|0,per=p.per,cnt={1:0,3:0,7:0,9:0},ri={1:30,3:33.5,7:37,9:40.5},cl={1:'--c1',3:'--c2',7:'--c3',9:'--c4'},tot=0,i;for(i=0;i<PR.length&&PR[i]<=X;i++)tot++;
  var dz=110/(tot/4),pos=[],col=[],lab=[];
  for(i=3;i<PR.length&&PR[i]<=X;i++){var q=PR[i],d=q%10;cnt[d]++;var t=2*Math.PI*q/per;pos.push(ri[d]*Math.cos(t),-55+cnt[d]*dz,ri[d]*Math.sin(t));pushC(col,C[cl[d]]);lab.push([q,cnt[1],cnt[3],cnt[7],cnt[9]]);}
  return points(pos,col,1.0,{labels:lab});},
 info:function(l){return nl(l[0])+' · …1: '+nl(l[1])+' · …3: '+nl(l[2])+' · …7: '+nl(l[3])+' · …9: '+nl(l[4]);},legend:[['…1','--c1'],['…3','--c2'],['…7','--c3'],['…9','--c4']]},
{id:'zeta',name:'Kritieke-lijnhelix',sub:'ζ(½ + it) rond een as',
 params:[{id:'T',label:'hoogte t tot',min:30,max:120,step:1,value:60},{id:'sc',label:'vergroting',min:4,max:20,step:1,value:10}],
 text:'<p>Langs de verticale as loopt t. Op elke hoogte staat de complexe waarde <b>ζ(½ + it)</b> als punt in het horizontale vlak. De kromme draait om de as en raakt hem precies bij de nulpunten van ζ.</p><p>De gouden punten zijn die nulpunten: 14,13, 21,02, 25,01, 30,42, 32,94, …. Ze bepalen via de expliciete formule de golving in de priemtelling. De Riemann-hypothese zegt dat alle niet-triviale nulpunten op deze ene lijn liggen. Berekend met de formule van Riemann en Siegel, vanaf t = 10.</p>',
 cam:[70,10,90],build:function(p){var T=p.T,sc=p.sc,pts=[],zeros=[],zl=[],lab=[],pp=[],pc=[],prevZ=null,prevT=0,y0=-55,ys=110/(T-10);
  for(var t=10;t<=T;t+=0.01){var Z=rsZ(t),th=rsTheta(t),re=Z*Math.cos(th),im=-Z*Math.sin(th),y=y0+(t-10)*ys;pts.push(re*sc,y,im*sc);
    if(Math.round(t*100)%25===0){pp.push(re*sc,y,im*sc);pushC(pc,C['--s1']);lab.push([t,Math.abs(Z)]);}
    if(prevZ!==null&&(prevZ<0)!==(Z<0)){var tz=prevT+(t-prevT)*prevZ/(prevZ-Z);zeros.push(0,y0+(tz-10)*ys,0);pushC(zl,C['--s2']);lab.push([tz,0]);}prevZ=Z;prevT=t;}
  var g=new THREE.Group();g.add(polyline(pts,C['--s1'],0.95));g.add(lines([0,-58,0,0,58,0],C['--ink2'],0.8));g.add(points(pp,pc,0.01,{labels:lab.filter(function(l){return l[1]>0;})}));
  var zp=points(zeros,zl,2.6,{labels:lab.filter(function(l){return l[1]===0;})});g.add(zp);return g;},
 info:function(l){return l[1]===0?'nulpunt bij t ≈ '+nl(l[0],2):'t = '+nl(l[0],2)+' · |ζ| = '+nl(l[1],3);}},
{id:'crt',name:'CRT-kubus',sub:'modulo 5, 6 en 7 tegelijk',
 params:[{id:'k',label:'aantal keer 210',min:2,max:60,step:1,value:24},{id:'comp',label:'samengestelde getallen tonen',type:'check',value:false}],
 text:'<p>Volgens de Chinese reststelling hoort bij elk getal onder 210 precies één combinatie <b>(n mod 5, n mod 6, n mod 7)</b>: een hokje in een kubus van 5 × 6 × 7. Elk volgend blok van 210 komt in dezelfde hokjes terecht, als een klein torentje.</p><p>Priemen boven 7 kunnen alleen in de hokjes waar n mod 5 ≠ 0, n mod 6 = 1 of 5 en n mod 7 ≠ 0. Dat zijn 4 · 2 · 6 = 48 van de 210 torens, precies φ(210).</p>',
 cam:[90,70,110],build:function(p){var K=p.k|0,s=14,pos=[],col=[],lab=[],cp=[],cc=[];
  for(var n=1;n<210*K;n++){var a=n%5,b=n%6,c=n%7,j=Math.floor(n/210),x=(a-2)*s+((j%4)-1.5)*1.4,z=(c-3)*s+((Math.floor(j/4)%4)-1.5)*1.4,y=(b-2.5)*s*1.2+(Math.floor(j/16))*1.4;
    if(isP[n]){pos.push(x,y,z);pushC(col,n<=7?C['--s2']:C['--s1']);lab.push(n);}else if(p.comp){cp.push(x,y,z);pushC(cc,C['--faint']);}}
  var g=new THREE.Group();if(p.comp)g.add(points(cp,cc,0.6,{opacity:0.35}));g.add(points(pos,col,1.1,{labels:lab}));return g;},
 info:function(n){return n+' → ('+n%5+', '+n%6+', '+n%7+')';}},
{id:'torus',name:'Priemtorus',sub:'twee modulussen om een donut',
 params:[{id:'a',label:'rond de ring (a)',min:4,max:60,step:1,value:30,presets:[[6,'6'],[30,'30'],[42,'42']]},{id:'b',label:'rond de buis (b)',min:3,max:31,step:1,value:7,presets:[[5,'5'],[7,'7'],[11,'11']]},{id:'laps',label:'rondes',min:1,max:30,step:1,value:12}],
 text:'<p>Getal n gaat <b>a stappen rond de ring</b> en <b>b stappen rond de buis</b> van een donut. Na a · b getallen is elk punt van het rooster één keer bezocht; elke volgende ronde ligt iets verder naar buiten.</p><p>Priemen laten lege banen achter: ringposities die een deler met a delen, en de buispositie 0 modulo b. Met a = 30 en b = 7 blijven 8 van de 30 ringbanen en 6 van de 7 buisbanen over.</p>',
 cam:[0,90,110],build:function(p){var a=p.a|0,b=p.b|0,L=p.laps|0,R=40,pos=[],col=[],lab=[],knot=[];
  for(var n=1;n<=a*b*L;n++){var u=2*Math.PI*(n%a)/a,v=2*Math.PI*(n%b)/b,r=6+Math.floor((n-1)/(a*b))*0.5;var x=(R+r*Math.cos(v))*Math.cos(u),z=(R+r*Math.cos(v))*Math.sin(u),y=r*Math.sin(v);
    if(isP[n]){pos.push(x,y,z);pushC(col,C['--s1']);lab.push(n);}}
  for(var m=0;m<=a*b;m++){var u2=2*Math.PI*m/a,v2=2*Math.PI*m/b;knot.push((R+6*Math.cos(v2))*Math.cos(u2),6*Math.sin(v2),(R+6*Math.cos(v2))*Math.sin(u2));}
  var g=new THREE.Group();g.add(polyline(knot,C['--ink3'],0.35));g.add(points(pos,col,1.3,{labels:lab}));return g;},
 info:function(n,p){return n+' · ring '+(n%p.a)+' mod '+p.a+' · buis '+(n%p.b)+' mod '+p.b;}},
{id:'kristal',name:'Priemkristal',sub:'n = x + Ly + L²z',
 params:[{id:'L',label:'ribbe L',min:6,max:40,step:1,value:30,presets:[[6,'6'],[10,'10'],[30,'30'],[31,'31']]}],
 text:'<p>Schrijf n in grondtal L met drie cijfers en gebruik die als coördinaten: <b>n = x + L·y + L²·z</b>. Elk getal onder L³ krijgt een eigen roosterpunt.</p><p>De x-coördinaat is n mod L, dus priemen liggen alleen in φ(L) evenwijdige platen: 8 bij L = 30, 2 bij L = 6. Kies een priem L zoals 31 en het kristal wordt overal gelijk gevuld, op één lege plaat na.</p>',
 cam:[100,60,100],build:function(p){var L=p.L|0,s=90/L,pos=[],col=[],lab=[];for(var n=2;n<L*L*L&&n<=NMAX;n++){if(!isP[n])continue;var x=n%L,y=Math.floor(n/L)%L,z=Math.floor(n/(L*L));pos.push((x-L/2)*s,(z-L/2)*s,(y-L/2)*s);pushC(col,seqC(z/L));lab.push(n);}
  return points(pos,col,Math.max(0.7,s*0.45),{labels:lab});},info:function(n,p){var L=p.L;return n+' = '+(n%L)+' + '+L+'·'+(Math.floor(n/L)%L)+' + '+L+'²·'+Math.floor(n/(L*L));}},
{id:'hecke',name:'Hecke-cilinder',sub:'de hoeken van Gaussische priemen',
 params:[{id:'R',label:'grootste |a + bi|',min:20,max:300,step:5,value:150}],
 text:'<p>Neem van elke Gaussische priem a + bi de versie in het eerste kwadrant. Zet hem op een cilinder: <b>de hoek is vier keer zijn argument</b>, de hoogte zijn norm a² + b².</p><p>Hecke bewees in 1918 dat deze hoeken gelijk verdeeld zijn, net zoals priemen gelijk over restklassen verdeeld zijn. De cilinder vult zich dus overal even dicht, zonder voorkeursrichting.</p>',
 cam:[90,20,110],build:function(p){var R=p.R|0,pos=[],col=[],lab=[],H=R*R;for(var a=1;a<=R;a++)for(var b=0;b<=R;b++){var nn=a*a+b*b;if(nn>H)continue;var gp=b===0?(isP[a]&&a%4===3):(nn<=NMAX&&isP[nn]===1);if(!gp)continue;
    var t=4*Math.atan2(b,a);pos.push(40*Math.cos(t),-55+110*nn/H,40*Math.sin(t));pushC(col,b===0?C['--s2']:seqC(t/(2*Math.PI)));lab.push([a,b]);}
  return points(pos,col,1.1,{labels:lab});},info:function(l){return l[0]+' + '+l[1]+'i · norm '+(l[0]*l[0]+l[1]*l[1])+' · hoek '+nl(Math.atan2(l[1],l[0])*180/Math.PI,1)+'°';}},
{id:'eisen',name:'Eisenstein-kom',sub:'priemen in het zeshoekige rooster',
 params:[{id:'R',label:'straal',min:10,max:80,step:1,value:45},{id:'lift',label:'kromming',min:0,max:1.5,step:0.05,value:0.7}],
 text:'<p>Eisenstein-getallen a + bω, met ω een derdemachtswortel van 1, liggen in een <b>zeshoekig rooster</b>. Hun priemen hebben zesvoudige symmetrie. Elk punt staat op hoogte gelijk aan zijn norm a² − ab + b².</p><p>Gewone priemen ≡ 2 (mod 3) blijven priem en liggen op de zes stralen (goud). Priemen ≡ 1 (mod 3) splitsen en verschijnen als twaalf spiegelbeelden; 3 = −ω²(1 − ω)² is de enige vertakte priem.</p>',
 cam:[0,80,105],build:function(p){var R=p.R|0,s=55/R,pos=[],col=[],lab=[];for(var a=-R;a<=R;a++)for(var b=-R;b<=R;b++){var nn=a*a-a*b+b*b;if(nn<2||nn>R*R)continue;var gp=false,ax=false;
    if(b===0||a===0||a===b){var v=Math.abs(b===0?a:a===0?b:a);gp=isP[v]===1&&v%3===2;ax=true;}if(!gp)gp=nn<=NMAX&&isP[nn]===1;if(!gp)continue;
    var x=a-b/2,y=b*Math.sqrt(3)/2;pos.push(x*s,-30+p.lift*70*nn/(R*R),y*s);pushC(col,ax&&nn%3!==0&&!isP[nn]?C['--s2']:C['--s1']);lab.push([a,b]);}
  return points(pos,col,1.5,{labels:lab});},info:function(l){var a=l[0],b=l[1];return a+(b<0?' − ':' + ')+Math.abs(b)+'ω · norm '+(a*a-a*b+b*b);}},
{id:'keten',name:'Kettingtoren',sub:'p → 2p + 1 recht omhoog',
 params:[{id:'x',label:'priemen tot',min:10000,max:2000000,step:10000,value:500000},{id:'all',label:'alle priemen tonen',type:'check',value:true}],
 text:'<p>Alle getallen liggen op één helix: <b>één ronde per verdubbeling</b>. Getal n staat op hoogte log₂(n + 1) en op de hoek die bij het deel achter de komma hoort.</p><p>Omdat (2p + 1) + 1 = 2(p + 1), staat 2p + 1 precies één ronde recht boven p. Een Cunningham-keten p → 2p + 1 → 4p + 3 → … wordt daardoor een verticale lijn (goud). Tot 500.000 begint de langste bij 89: 89, 179, 359, 719, 1439, 2879.</p>',
 cam:[90,30,110],build:function(p){var X=p.x|0,top=Math.log2(X+1),bot=2,ys=110/(top-bot),R=38,pos=[],col=[],lab=[],ch=[],cp=[],ccol=[],chl=[];
  function P3(n){var h=Math.log2(n+1),t=2*Math.PI*(h-Math.floor(h));return [R*Math.cos(t),-55+(h-bot)*ys,R*Math.sin(t)];}
  for(var i=1;i<PR.length&&PR[i]<=X;i++){var q=PR[i],v=P3(q),inC=(2*q+1<=NMAX&&isP[2*q+1]&&2*q+1<=X)||(q%2===1&&isP[(q-1)/2]&&q>5);
    if(2*q+1<=X&&isP[2*q+1]){var w=P3(2*q+1);ch.push(v[0],v[1],v[2],w[0],w[1],w[2]);}
    var len=1,r=q;while(2*r+1<=NMAX&&isP[2*r+1]){r=2*r+1;len++;}
    if(inC){cp.push(v[0],v[1],v[2]);pushC(ccol,chainStart(q)>=4?C['--s2']:C['--s1']);chl.push([q,len]);}else if(p.all){pos.push(v[0],v[1],v[2]);pushC(col,C['--faint']);lab.push([q,1]);}}
  var g=new THREE.Group();if(p.all)g.add(points(pos,col,0.5,{labels:lab,opacity:0.5}));g.add(lines(ch,C['--s2'],0.9));g.add(points(cp,ccol,1.2,{labels:chl}));return g;},
 info:function(l){var q=l[0],c=[q],r=q;while(2*r+1<=NMAX&&isP[2*r+1]){r=2*r+1;c.push(r);}return c.length>1?'keten vanaf '+q+': '+c.join(' → '):q+' (geen 2p + 1)';}},
{id:'etage',name:'Etagespiraal',sub:'priemen, semipriemen en hoger',
 params:[{id:'n',label:'getallen',min:2000,max:40000,step:1000,value:12000},{id:'gap',label:'afstand tussen etages',min:3,max:20,step:1,value:9}],
 text:'<p>De Sacks-spiraal, maar elk getal staat op de <b>etage van zijn aantal priemfactoren</b> Ω(n), met herhaling. Etage 1 zijn de priemen, etage 2 de semipriemen uit de kwadraatregel, etage 3 de producten van drie priemen, enzovoort.</p><p>De krommen van de priemen op etage 1 keren op de etages erboven terug als hun veelvouden. Volgens Erdős en Kac is Ω(n) ongeveer normaal verdeeld rond ln ln n; hier, tot 12.000, is etage 2 de drukste.</p>',
 cam:[90,70,100],build:function(p){var N=p.n|0,s=50/Math.sqrt(N),pos=[],col=[],lab=[],cl=[C['--s1'],C['--s2'],C['--s3']];
  for(var n=2;n<=N;n++){var o=Omega(n),r=Math.sqrt(n),t=2*Math.PI*r;pos.push(s*r*Math.cos(t),-50+(o-1)*p.gap,s*r*Math.sin(t));pushC(col,o<=3?cl[o-1]:seqC(0.3+0.12*o));lab.push(n);}
  return points(pos,col,0.85,{labels:lab});},info:function(n){return n+' = '+factor(n)+' · Ω = '+Omega(n);},legend:[['Ω = 1, priem','--s1'],['Ω = 2','--s2'],['Ω = 3','--s3']]}
];
function chainStart(q){var len=1,r=q;while(2*r+1<=NMAX&&isP[2*r+1]){r=2*r+1;len++;}var s=q;while(s>2&&s%2===1&&isP[(s-1)/2]){s=(s-1)/2;len++;}return len;}
H3.forEach(function(h){h.group=3;});V=V.concat(H3);

/* ---------------- stage ---------------- */
var stage=document.getElementById('stage'),renderer=new THREE.WebGLRenderer({antialias:true,preserveDrawingBuffer:false});
renderer.setPixelRatio(Math.min(2,window.devicePixelRatio||1));stage.appendChild(renderer.domElement);
var scene=new THREE.Scene(),camera=new THREE.PerspectiveCamera(45,1.5,0.5,2000),controls=new THREE.OrbitControls(camera,renderer.domElement);
controls.enableDamping=true;controls.dampingFactor=0.08;var reduce=window.matchMedia('(prefers-reduced-motion: reduce)').matches;controls.autoRotate=!reduce;controls.autoRotateSpeed=0.9;
var cur=null,obj=null,state={};
function size(){var w=stage.clientWidth,h=Math.max(300,Math.min(window.innerHeight*0.72,w*0.68));stage.style.height=h+'px';renderer.setSize(w,h);camera.aspect=w/h;camera.updateProjectionMatrix();}
function dispose(o){o.traverse(function(c){if(c.geometry)c.geometry.dispose();if(c.material)c.material.dispose();});}
function rebuild(){if(obj){scene.remove(obj);dispose(obj);}obj=cur.build(state[cur.id]);scene.add(obj);scene.background=C['--kaart'];}
function select(id,keepCam){cur=V.filter(function(v){return v.id===id;})[0]||V[0];if(!state[cur.id]){state[cur.id]={};cur.params.forEach(function(p){state[cur.id][p.id]=p.value;});}
  rebuild();if(!keepCam){camera.position.set(cur.cam[0],cur.cam[1],cur.cam[2]);controls.target.set(0,0,0);controls.update();}
  document.getElementById('vt').textContent=cur.name;document.getElementById('vs').textContent=cur.sub;document.getElementById('vx').innerHTML=cur.text;var lgd=cur.legend||[['priem','--s1'],['tweeling of bijzonder','--s2'],['samengesteld','--faint']];document.getElementById('lg').innerHTML=lgd.map(function(l){return '<span><i style="background:var('+l[1]+')"></i>'+l[0]+'</span>';}).join('');
  [].forEach.call(document.querySelectorAll('.thumb'),function(b){b.setAttribute('aria-pressed',b.dataset.id===cur.id?'true':'false');});
  renderControls();try{if(location.hash!=='#'+cur.id)history.replaceState(null,'','#'+cur.id);}catch(e){}}
function stepUnit(p){var u=Math.pow(10,Math.round(Math.log10((p.max-p.min)/100)));return Math.max(p.step,u);}
function stepRow(p){var u=stepUnit(p),dec=Math.max(0,-Math.floor(Math.log10(u)));return '<div class="stp" role="group" aria-label="'+p.label+' stapsgewijs">'+[-10,-1,1,10].map(function(k){var d=+(k*u).toFixed(dec);return '<button type="button" data-d="'+d+'">'+(d>0?'+':'−')+nl(Math.abs(d),dec)+'</button>';}).join('')+'</div>';}
function renderControls(){var box=document.getElementById('ctl'),st=state[cur.id];box.innerHTML='';
  cur.params.forEach(function(p){var w=document.createElement('div');w.className='ctl';var id='p-'+cur.id+'-'+p.id;
    if(p.type==='check'){w.innerHTML='<label class="chk"><input type="checkbox" id="'+id+'"'+(st[p.id]?' checked':'')+'> '+p.label+'</label>';box.appendChild(w);
      w.querySelector('input').addEventListener('change',function(e){st[p.id]=e.target.checked;rebuild();});return;}
    w.innerHTML='<label for="'+id+'"><span>'+p.label+'</span><output id="'+id+'-o"></output></label><input type="range" id="'+id+'" min="'+p.min+'" max="'+p.max+'" step="'+p.step+'" value="'+st[p.id]+'">'+stepRow(p)+(p.presets?'<div class="pre">'+p.presets.map(function(q){return '<button type="button" data-v="'+q[0]+'">'+q[1]+'</button>';}).join('')+'</div>':'');
    box.appendChild(w);var inp=w.querySelector('input'),out=w.querySelector('output');function show(){out.textContent=nl(st[p.id],p.step<1?(p.step<0.01?4:2):0);}show();var to=null;
    inp.addEventListener('input',function(){st[p.id]=+inp.value;show();clearTimeout(to);to=setTimeout(rebuild,p.id==='n'||p.id==='pmax'?120:16);});
    [].forEach.call(w.querySelectorAll('.stp button'),function(b){b.addEventListener('click',function(){var dec=Math.max(0,-Math.floor(Math.log10(p.step))),v=Math.min(p.max,Math.max(p.min,st[p.id]+(+b.dataset.d)));st[p.id]=+v.toFixed(dec);inp.value=st[p.id];show();rebuild();});});
    [].forEach.call(w.querySelectorAll('.pre button'),function(b){b.addEventListener('click',function(){st[p.id]=+b.dataset.v;inp.value=b.dataset.v;show();rebuild();});});
    w._sync=function(){inp.value=st[p.id];show();};});}
/* tooltip */
var ray=new THREE.Raycaster(),mouse=new THREE.Vector2(),tip=document.getElementById('tip');
renderer.domElement.addEventListener('pointermove',function(e){var r=renderer.domElement.getBoundingClientRect();mouse.x=(e.clientX-r.left)/r.width*2-1;mouse.y=-(e.clientY-r.top)/r.height*2+1;ray.setFromCamera(mouse,camera);
  ray.params.Points.threshold=camera.position.length()/220;var hits=ray.intersectObject(obj,true).filter(function(h){return h.object.userData.labels;});
  if(!hits.length){tip.hidden=true;return;}var h=hits[0],L=h.object.userData.labels,i=h.instanceId!=null?h.instanceId:h.index;if(L[i]==null){tip.hidden=true;return;}
  tip.textContent=cur.info(L[i],state[cur.id]);tip.hidden=false;var X=e.clientX+14,Y=e.clientY+14,w=tip.offsetWidth;if(X+w>innerWidth-8)X=e.clientX-w-14;tip.style.left=X+'px';tip.style.top=Y+'px';});
renderer.domElement.addEventListener('pointerleave',function(){tip.hidden=true;});
renderer.domElement.addEventListener('pointerdown',function(){controls.autoRotate=false;document.getElementById('spin').checked=false;});
document.getElementById('spin').checked=!reduce;document.getElementById('spin').addEventListener('change',function(e){controls.autoRotate=e.target.checked;});
document.getElementById('reset').addEventListener('click',function(){camera.position.set(cur.cam[0],cur.cam[1],cur.cam[2]);controls.target.set(0,0,0);});
/* thumbnails */
function thumbs(){var tr=new THREE.WebGLRenderer({antialias:true,preserveDrawingBuffer:true});tr.setPixelRatio(1);tr.setSize(240,160);var cam=new THREE.PerspectiveCamera(45,1.5,0.5,2000),sc=new THREE.Scene();sc.background=C['--kaart'];
  V.forEach(function(v){var st={};v.params.forEach(function(p){st[p.id]=p.value;});var o=v.build(st);sc.add(o);cam.position.set(v.cam[0],v.cam[1],v.cam[2]);cam.lookAt(0,0,0);tr.render(sc,cam);
    var img=document.querySelector('.thumb[data-id="'+v.id+'"] img');if(img)img.src=tr.domElement.toDataURL('image/png');sc.remove(o);dispose(o);});
  tr.dispose();if(tr.forceContextLoss)tr.forceContextLoss();}
var nav=document.getElementById('thumbs'),nav2=document.getElementById('thumbs2');function tb(v,i){return '<button type="button" class="thumb" data-id="'+v.id+'" aria-pressed="false"><img alt="" width="240" height="160"><span class="tn">'+(i+1<10?'0':'')+(i+1)+'</span><b>'+v.name+'</b></button>';}
nav.innerHTML=V.filter(function(v){return v.group===1;}).map(tb).join('');nav2.innerHTML=V.filter(function(v){return v.group===2;}).map(function(v,i){return tb(v,i+10);}).join('');
var nav3=document.getElementById('thumbs3');nav3.innerHTML=V.filter(function(v){return v.group===3;}).map(function(v,i){return tb(v,i+20);}).join('');
nav3.addEventListener('click',function(e){var b=e.target.closest('.thumb');if(b){select(b.dataset.id);stage.scrollIntoView({behavior:reduce?'auto':'smooth',block:'nearest'});}});
nav2.addEventListener('click',function(e){var b=e.target.closest('.thumb');if(b){select(b.dataset.id);stage.scrollIntoView({behavior:reduce?'auto':'smooth',block:'nearest'});}});
nav.addEventListener('click',function(e){var b=e.target.closest('.thumb');if(b){select(b.dataset.id);stage.scrollIntoView({behavior:reduce?'auto':'smooth',block:'nearest'});}});
/* theme */
function retheme(){readTheme();if(cur)rebuild();setTimeout(thumbs,30);}
var mq=window.matchMedia('(prefers-color-scheme: dark)');if(mq.addEventListener)mq.addEventListener('change',retheme);new MutationObserver(retheme).observe(root,{attributes:true,attributeFilter:['data-theme']});
window.addEventListener('resize',size);window.addEventListener('hashchange',function(){var id=location.hash.slice(1);if(id&&(!cur||id!==cur.id))select(id);});
readTheme();size();select((location.hash||'#twister').slice(1));setTimeout(thumbs,60);
var clock=new THREE.Clock();(function loop(){requestAnimationFrame(loop);var dt=clock.getDelta();if(obj&&obj.userData.update&&obj.userData.update(state[cur.id],dt)){rebuild();var w=document.getElementById('p-twister-alpha');if(w){w.value=state.twister.alpha;var o=document.getElementById('p-twister-alpha-o');if(o)o.textContent=nl(state.twister.alpha,2);}}
  controls.update();renderer.render(scene,camera);})();
})();
