const fs=require('fs');
let html=fs.readFileSync(process.argv[2],'utf8');let js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
js=js.replace("om:depth===1?(linear?0.15:0.2)*Math.PI:0.6*Math.PI*rho","om:globalThis.OML*Math.PI");
js=js.replace("function decOm(st,x){return Math.min(st.linear?(x<600?0.25*Math.PI:x<50000?0.167*Math.PI:st.om):st.om,st.gmax/x);}","function decOm(st,x){return Math.min(st.om,st.gmax/x);}");
js=js.replace("const done=[c];decCommit(st,c,v);let bad=0,cc=c+2;\n for(let i=0;i<10;i++,cc+=2){const root=powerRoot(cc);","const done=[c];decCommit(st,c,v);let bad=0,cc=c;\n for(let i=0;i<globalThis.LOOK;i++){cc++;while(!decCand(st,cc))cc++;const root=powerRoot(cc);");
js=js.replace("if(Math.abs(q-0.5)<0.2&&st.qs.length===1)","if(Math.abs(q-0.5)<globalThis.WIN)");if(!js.includes("globalThis.LOOK")||!js.includes("globalThis.WIN"))throw 1;
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1500});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,decStates};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(1000000),K=G.length;let seed=777;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};globalThis.LOOK=10;globalThis.WIN=0.2;
for(const [lo,hi,n] of [[1000,5000,10],[5000,20000,10],[20000,100000,10],[100000,500000,10],[500000,1800000,10]]){let out=`n in ${lo}-${hi}:`;const starts=[];for(let i=0;i<n;i++)starts.push(Math.floor(lo+rnd()*(hi-lo)));
 for(const om of [0.12,0.11,0.1,0.09]){globalThis.OML=om;let bad=0,tot=0,badC=0;
  for(const S of starts){if(om*Math.PI*(S+1100)>G[K-1])continue;m.decStates.clear();const b0=bad;for(let p=S;p<=S+1000;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,K,4,true)!==q)bad++;}if(bad>b0)badC++;}
  out+=`  ${om}: ${bad} wrong of ${tot} (${badC} circles)`;}
 console.log(out);}
