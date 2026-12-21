(()=>{$('mode').value='gap';reset();paused=true;while(S.n<400)place();const bad=[];
for(let i=0;i<S.n&&bad.length<4;i++){if(Math.abs(Y[i]-R[i])<1e-7)continue;const c=[];cellRange(X[i]-R[i]-S.maxR,X[i]+R[i]+S.maxR,Y[i]-R[i]-S.maxR,Y[i]+R[i]+S.maxR,j=>{if(j===i)return;const d=Math.hypot(X[i]-X[j],Y[i]-Y[j])-R[i]-R[j];if(d<1e-6)c.push([j,+d.toExponential(1),+(X[j]-X[i]).toFixed(3),+(Y[j]-Y[i]).toFixed(3)]);});
 let ok=false;const lo=c.filter(q=>q[3]<0);for(let a=0;a<lo.length;a++)for(let b=a+1;b<lo.length;b++)if(lo[a][2]*lo[b][2]<=0)ok=true;if(!ok)bad.push({i,x:+X[i].toFixed(3),y:+Y[i].toFixed(3),r:R[i],c});}
return JSON.stringify(bad);})()
