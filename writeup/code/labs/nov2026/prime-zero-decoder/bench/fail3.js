const B=require('./core.js');const K=60000;B.zeros(K);const {Dec,isP}=B;
const lamOf=m=>{for(let d=2;d*d<=m;d++){if(m%d===0){let t=m;while(t%d===0)t/=d;return t===1?Math.log(d):0;}}return Math.log(m);};
let seed=99;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const starts=[];for(let i=0;i<25;i++)starts.push(Math.floor(5000+rnd()*100000));
for(const om of [0.1,0.085,0.07,0.06,0.05,0.04]){let out=`height ${om}:`;
 for(const [lagR,W] of [[0,12],[6,12],[12,12],[40,12],[40,30]]){let n=0,wrong=0,minM=9;
  for(const S of starts){const d=new Dec(S,{om:om*Math.PI,swapW:W});
   for(let c=d.lo;c<=S+260;c++)if(d.cand(c))d.commit(c,lamOf(c));
   for(let h=S+40;h<=S+200;h++){if(!d.cand(h)||!d.cand(h+2))continue;const v1=lamOf(h),v2=lamOf(h+2);if((v1>0)===(v2>0)||(!isP(h)&&v1>0)||(!isP(h+2)&&v2>0))continue;
    const en=()=>{let e=0;for(let x=h-W;x<=h+2+lagR;x++){const r=d.sample(x,0);e+=r*r;}return e;};
    for(let m=h+3+lagR;m<=S+260;m++)if(d.cand(m)){d.undo(m);}
    d.D.clear();const e0=en();d.undo(h);d.undo(h+2);d.commit(h,v1?0:Math.log(h));d.commit(h+2,v2?0:Math.log(h+2));const e1=en();d.undo(h);d.undo(h+2);d.commit(h,v1);d.commit(h+2,v2);
    for(let m=h+3+lagR;m<=S+260;m++)if(d.cand(m))d.commit(m,lamOf(m));
    n++;if(!(e0<e1))wrong++;}}
  out+=`  right side ${lagR}, left ${W}: ${wrong}/${n}`;}
 console.log(out);}
