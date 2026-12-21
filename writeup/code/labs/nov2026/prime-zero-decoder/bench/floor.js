const B=require('./core.js');const K=60000;B.zeros(K);const {Dec,isP}=B;
const lamOf=m=>{for(let d=2;d*d<=m;d++){if(m%d===0){let t=m;while(t%d===0)t/=d;return t===1?Math.log(d):0;}}return Math.log(m);};
for(const taper of ['sharp','tukey7','hann','welch']){for(const om of [0.045,0.02]){let out=`${taper.padEnd(7)} height ${om}:`;
 for(const P of [1000,5000,20000]){let s2=0,n=0,mean=0;
  for(const S of [30000,60000,90000]){const d=new Dec(S,{om:om*Math.PI,taper,fill:'mu',P});for(let m=d.lo;m<=S+60+P+10;m++)if(d.cand(m))d.dec.set(m,lamOf(m));
   for(let x=S+1;x<=S+60;x+=3){const r=d.sample(x,0);s2+=r*r;mean+=r;n++;}}
  out+=`  window ${P}: rms ${Math.sqrt(s2/n).toExponential(2)} (mean ${(mean/n).toExponential(1)})`;}
 console.log(out);}}
