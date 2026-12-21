const fs=require('fs');
const load=f=>{const html=fs.readFileSync(f,'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1425});return new Function('$',js.slice(a,b)+';return {zetaZeros};')($)};
const N=T=>T/(2*Math.PI)*Math.log(T/(2*Math.PI*Math.E))+7/8;
const o=load(process.argv[2]),n=load(process.argv[3]);
let t=Date.now();const A=o.zetaZeros(500000);const ta=Date.now()-t;t=Date.now();const B=n.zetaZeros(500000);const tb=Date.now()-t;
console.log(`step 0.02: ${A.length} zeros, ${ta} ms, last ${A[A.length-1].toFixed(3)}, N(T)=${N(A[A.length-1]).toFixed(1)}`);
console.log(`step 0.06 + pair check: ${B.length} zeros, ${tb} ms, last ${B[B.length-1].toFixed(3)}, N(T)=${N(B[B.length-1]).toFixed(1)}`);
let i=0,j=0,oa=[],ob=[],md=0;while(i<A.length&&j<B.length){const d=A[i]-B[j];if(Math.abs(d)<1e-6){md=Math.max(md,Math.abs(d));i++;j++}else if(d<0){oa.push(A[i]);i++}else{ob.push(B[j]);j++}}
console.log('only in old',oa.length,oa.slice(0,6),'only in new',ob.length,ob.slice(0,12),'largest difference of matched',md);
let ord=0;for(let k=1;k<B.length;k++)if(B[k]<=B[k-1])ord++;console.log('out of order',ord);
