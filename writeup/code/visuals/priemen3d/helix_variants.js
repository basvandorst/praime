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
 text:'<p>Dezelfde twee strengen 6k − 1 en 6k + 1, met drie soorten verbindingen. <b>Tweelingen</b> (goud) liggen dwars op dezelfde trede. <b>Neven</b> (groen) lopen schuin naar de andere streng één trede hoger: 6k + 1 en 6k + 5. <b>Sexy paren</b> (blauw) lopen langs één streng naar de volgende trede.</p><p>Volgens Hardy en Littlewood zijn er evenveel neven als tweelingen, en twee keer zoveel sexy paren. Tot 6000 tel je er 166, 165 en 322 (alleen paren met beide getallen boven 3).</p>',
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
 text:'<p>Elke priem p krijgt hoogte p en ligt op een afstand van de as die gelijk is aan <b>het gat tot de volgende priem</b>. De doorschijnende ringen tekenen een kegel met straal ln p: de gemiddelde gatlengte volgens de priemgetalstelling.</p><p>De wolk vult de kegel zoals Cramérs toevalsmodel voorspelt: de meeste gaten zitten binnen de ring, maar enkele steken ver uit. Het record hier is 114, na 492.113 (bij het maximum van de schuif).</p>',
 cam:[110,30,110],build:function(p){var pos=[],col=[],lab=[],rings=[],ang=p.ang*Math.PI/180,k=1.2,hs=110/p.pmax;
  for(var i=1;i<PR.length-1&&PR[i]<=p.pmax;i++){var q=PR[i],g=PR[i+1]-q,t=i*ang,r=g*k;pos.push(r*Math.cos(t),-55+q*hs,r*Math.sin(t));pushC(col,seqC(Math.min(1,g/Math.log(q)/3)));lab.push([q,g]);}
  for(var j=1;j<=12;j++){var x=p.pmax*j/12;ring(rings,0,-55+x*hs,0,Math.log(x)*k,64);}
  var g=new THREE.Group();g.add(lines(rings,C['--s2'],0.55));g.add(points(pos,col,0.9,{labels:lab,opacity:0.8}));return g;},
 info:function(l){return 'na '+nl(l[0])+' komt een gat van '+l[1]+' (ln p = '+nl(Math.log(l[0]),1)+')';}},
{id:'gbkegel',name:'Goldbach-kegel',sub:'alle paren p + q = 2n',
 params:[{id:'n',label:'even getallen tot',min:500,max:5000,step:100,value:2400}],
 text:'<p>Op hoogte n liggen alle manieren om 2n te schrijven als p + q. Elk paar ligt symmetrisch rond n: <b>p = n − d en q = n + d</b>. De afstand d is de straal, zodat elk even getal een ring van punten krijgt binnen een kegel met straal n.</p><p>Zou het vermoeden van Goldbach ergens falen, dan was dat een lege laag. Er is er geen: de kegel wordt naar boven alleen voller. Gouden punten zijn paren van twee tweelingpriemen.</p>',
 cam:[100,60,110],build:function(p){var M=p.n|0,pos=[],col=[],lab=[],dz=110/M,s=50/M;
  for(var n=3;n<=M;n++){for(var d=0;d<=n-2;d++){var a=n-d,b=n+d;if(!isP[a]||!isP[b])continue;var t=d*GA;pos.push(s*2*d*Math.cos(t)*0.5,-55+n*dz,s*2*d*Math.sin(t)*0.5);pushC(col,((isP[a+2]||isP[a-2])&&(isP[b+2]||isP[b-2]))?C['--s2']:seqC(0.3+0.7*d/n));lab.push([2*n,a,b]);}}
  return points(pos,col,0.8,{labels:lab,opacity:0.85});},info:function(l){return l[0]+' = '+l[1]+' + '+l[2];}},
{id:'ulamkegel',name:'Ulam-kegel',sub:'de vierkante spiraal opgerold',
 params:[{id:'side',label:'zijde van de spiraal',min:41,max:301,step:2,value:161},{id:'comp',label:'samengestelde getallen tonen',type:'check',value:false}],
 text:'<p>De Ulam-spiraal heeft vierkante ringen. Hier wordt <b>elke ring een cirkel op hoogte k</b>, met straal k, zodat de spiraal een kegel wordt. Een getal houdt zijn hoek uit de vierkante spiraal.</p><p>De beroemde diagonalen van Ulam worden rechte lijnen die schuin over de kegel omhoog lopen. Elke diagonaal is een kwadratische veelterm zoals 4k² − 2k + 41; de rijke zie je als dichte ribben.</p>',
 cam:[0,110,110],build:function(p){var S=p.side|0,N=S*S,x=0,y=0,dx=1,dy=0,seg=1,steps=0,turns=0,K=(S-1)/2,sc=55/K,pos=[],col=[],lab=[],cp=[],cc=[];
  for(var n=1;n<=N;n++){var k=Math.max(Math.abs(x),Math.abs(y));if(k>0){var t=Math.atan2(y,x),X=sc*k*Math.cos(t),Z=-sc*k*Math.sin(t),Y=-50+k*sc*1.0;
      if(isP[n]){pos.push(X,Y,Z);pushC(col,C['--s1']);lab.push(n);}else if(p.comp){cp.push(X,Y,Z);pushC(cc,C['--faint']);}}
    x+=dx;y+=dy;steps++;if(steps===seg){steps=0;var tt=dx;dx=-dy;dy=tt;turns++;if(turns%2===0)seg++;}}
  var g=new THREE.Group();if(p.comp)g.add(points(cp,cc,0.6,{opacity:0.4}));g.add(points(pos,col,1.0,{labels:lab}));return g;},
 info:function(n){return String(n);}},
{id:'restkegel',name:'Restklassenkegel',sub:'elke modulus een ring',
 params:[{id:'mmax',label:'grootste modulus',min:8,max:48,step:1,value:30},{id:'x',label:'priemen tot',min:10000,max:2000000,step:10000,value:1000000}],
 text:'<p>Op hoogte m ligt een ring met <b>m vakjes, één per rest modulo m</b>. Elke bol is zo groot als het aantal priemen tot x in die rest. Omdat de ringen meegroeien met m, vormt het geheel een kegel.</p><p>Vakjes die een deler met m delen, blijven leeg (op de priem zelf na). Alle andere bollen zijn bijna even groot: de stelling van Dirichlet. De kleine verschillen zijn de Chebyshev-voorkeur; wijs een bol aan voor de telling.</p>',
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
