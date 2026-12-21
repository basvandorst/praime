const B=require('./core.js');const K=60000;const G=B.zeros(K);
for(const om of [0.045]){for(const zs of ['q0.01','q0.001','q0.0001']){let out=`height ${om} ${zs}:`;
 for(const x0 of [10000,50000,100000]){let s2=0,n=0;for(let x=x0;x<x0+200;x+=2){const d=B.raw(x,om*Math.PI,'tukey7',zs)-B.raw(x,om*Math.PI,'tukey7','true');s2+=d*d;n++;}
  const Om=om*Math.PI,T=Om*x0,L=Math.log(x0),N=T/(2*Math.PI)*Math.log(T/(2*Math.PI*Math.E)),e=Number(zs.slice(1));
  const pred=(Math.PI/Om)*(2/Math.sqrt(x0))*L*(e/Math.sqrt(12))*Math.sqrt(N/2*0.9);
  out+=`  x=${x0}: rms ${Math.sqrt(s2/n).toExponential(2)} (predicted ${pred.toExponential(2)})`;}
 console.log(out);}}
