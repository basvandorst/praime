const fs=require('fs');
let html=fs.readFileSync(process.argv[2],'utf8');let js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
js=js.replace("om:depth===1?(linear?0.15:0.2)*Math.PI:0.6*Math.PI*rho","om:globalThis.OML*Math.PI");
js=js.replace("function decOm(st,x){return Math.min(st.linear?(x<600?0.25*Math.PI:x<50000?0.167*Math.PI:st.om):st.om,st.gmax/x);}","function decOm(st,x){return Math.min(st.om,st.gmax/x);}");
js=js.replace("const done=[c];decCommit(st,c,v);let bad=0,cc=c+2;\n for(let i=0;i<10;i++,cc+=2){const root=powerRoot(cc);","const done=[c];decCommit(st,c,v);let bad=0,cc=c;\n for(let i=0;i<globalThis.LOOK;i++){cc++;while(!decCand(st,cc))cc++;const root=powerRoot(cc);");
js=js.replace("if(Math.abs(q-0.5)<0.2&&st.qs.length===1)","if(Math.abs(q-0.5)<globalThis.WIN)");if(!js.includes("globalThis.LOOK")||!js.includes("globalThis.WIN"))throw 1;
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1500});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannDecode,decStates};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(300000),K=G.length;
for(const S of [20000,100000,400000]){for(const [depth,LOOK,WIN] of [[1,10,0.2],[4,10,0.2],[4,10,0.3],[4,6,0.3],[6,8,0.3]]){globalThis.LOOK=LOOK;globalThis.WIN=WIN;let out=`n=${S} depth ${depth} look ${LOOK} window ${WIN}:`;
 for(const om of [0.15,0.13,0.115,0.1,0.085,0.07]){globalThis.OML=om;m.decStates.clear();let ok=0,tot=0;
  for(let p=S;p<=S+1200;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,K,depth,true)===q)ok++;}
  out+=`  ${om}: ${ok}/${tot}`;}
 console.log(out);}}
