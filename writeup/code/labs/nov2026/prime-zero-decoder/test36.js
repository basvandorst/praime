const fs=require('fs');
let html=fs.readFileSync(process.argv[2],'utf8');let js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
js=js.replace("om:depth===1?(linear?0.167:0.2)*Math.PI","om:depth===1?(linear?globalThis.OML:globalThis.OMS)*Math.PI");
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1500});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,decStates};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(1000000),K=G.length;
for(const S of [20000,100000,400000,1000000]){const N2=S+1500;let out=`n=${S}:`;
 for(const om of [0.167,0.15,0.135,0.12,0.105]){globalThis.OML=om;globalThis.OMS=om;m.decStates.clear();let okL=0,okS=0,tot=0;
  for(let p=S;p<=N2;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,K,1,true)===q)okL++;if(S<=100000&&m.riemannDecode(p,S,K)===q)okS++;}
  out+=`  ${om}: linear ${okL}/${tot}`+(S<=100000?` search ${okS}/${tot}`:'');}
 console.log(out);}
