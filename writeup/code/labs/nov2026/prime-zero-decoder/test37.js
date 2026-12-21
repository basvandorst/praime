const fs=require('fs');
let html=fs.readFileSync(process.argv[2],'utf8');let js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
js=js.replace("om:depth===1?(linear?0.167:0.2)*Math.PI","om:depth===1?(linear?globalThis.OML:0.2)*Math.PI");
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1500});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,decStates};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(1000000),K=G.length;let seed=99;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
for(const [lo,hi] of [[50000,100000],[100000,300000],[300000,700000],[700000,1300000]]){let out=`n in ${lo}-${hi}:`;const starts=[];for(let i=0;i<12;i++)starts.push(Math.floor(lo+rnd()*(hi-lo)));
 for(const om of [0.15,0.14,0.13]){globalThis.OML=om;let bad=0,tot=0,badC=0;
  for(const S of starts){if(om*Math.PI*(S+1300)>G[K-1])continue;m.decStates.clear();let b0=bad;for(let p=S;p<=S+1200;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,K,1,true)!==q)bad++;}if(bad>b0)badC++;}
  out+=`  ${om}: ${bad} wrong of ${tot} (${badC} circles)`;}
 console.log(out);}
