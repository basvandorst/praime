const fs=require('fs');
let html=fs.readFileSync(process.argv[2],'utf8');let js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
js=js.replace("function Zt(t){","function Zt(t){globalThis.NZ=(globalThis.NZ||0)+1;");
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1500});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,Zt};')($);
let t=Date.now();const G=m.zetaZeros(1000000);const tt=Date.now()-t;const n=globalThis.NZ;
t=Date.now();let s=0;for(let i=0;i<200000;i++)s+=m.Zt(500000+i*0.37);const per=(Date.now()-t)/200000;
console.log(`total ${tt} ms; Zt calls ${n} (${(n/G.length).toFixed(2)} per zero); one Zt at height 500k costs ${(per*1000).toFixed(1)} µs; refinement share about ${(100*n*per*0.75/tt).toFixed(0)}%`);
