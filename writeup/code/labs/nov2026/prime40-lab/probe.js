(()=>{const t0=performance.now();let steps=0;while(!S.full&&steps<3000000){step();steps++;if(performance.now()-t0>200000)break;}
for(let i=0;i<4000&&S.awake.length;i++)step();
let maxOv=0,out=0,pairs=0;const n=S.n,idx=[];for(let i=0;i<n;i++)idx.push(i);
for(let i=0;i<n;i++){if(X[i]<R[i]-1e-6||X[i]>S.W-R[i]+1e-6||Y[i]>100-R[i]+1e-6)out++;}
const cs=S.cs,cells=new Map();for(let i=0;i<n;i++){const k=Math.floor(X[i]/cs)+','+Math.floor(Y[i]/cs);(cells.get(k)||cells.set(k,[]).get(k)).push(i);}
for(let i=0;i<n;i++){const cx=Math.floor(X[i]/cs),cy=Math.floor(Y[i]/cs),rng=Math.ceil((R[i]+S.maxR)/cs);for(let a=-rng;a<=rng;a++)for(let b=-rng;b<=rng;b++){const L=cells.get((cx+a)+','+(cy+b));if(!L)continue;for(const j of L){if(j<=i)continue;const d=Math.hypot(X[i]-X[j],Y[i]-Y[j]);if(d<R[i]+R[j]){pairs++;const o=(R[i]+R[j]-d)/Math.min(R[i],R[j]);if(o>maxOv)maxOv=o;}}}}
draw();return JSON.stringify({W:S.W,s:S.s,n,full:S.full,blocked:S.blocked,steps,sec:+((performance.now()-t0)/1000).toFixed(1),awake:S.awake.length,maxRelOverlap:+maxOv.toFixed(3),touching:pairs,out,lastPrime:PR[n],gaps10:Array.from(GAPS.slice(0,10)).join(",")});})()
