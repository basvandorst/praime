const fs=require('fs');
class Color{constructor(h){if(typeof h==='string'){const n=parseInt(h.replace('#',''),16);this.r=(n>>16&255)/255;this.g=(n>>8&255)/255;this.b=(n&255)/255;}else{this.r=this.g=this.b=0;}}
  clone(){const c=new Color();c.r=this.r;c.g=this.g;c.b=this.b;return c;} lerp(o,t){if(!(o instanceof Color))throw Error('lerp needs Color');this.r+=(o.r-this.r)*t;this.g+=(o.g-this.g)*t;this.b+=(o.b-this.b)*t;return this;}
  getHSL(t){t.l=(Math.max(this.r,this.g,this.b)+Math.min(this.r,this.g,this.b))/2;return t;}}
class Obj{constructor(){this.children=[];this.userData={};this.position={set(){}};} add(c){this.children.push(c);} traverse(f){f(this);this.children.forEach(c=>c.traverse?c.traverse(f):f(c));}}
class Attr{constructor(a,n){if(a.some(v=>!Number.isFinite(v)))throw Error('non-finite attribute');this.array=a;this.count=a.length/n;}}
class Geo{constructor(){this.attributes={};} setAttribute(k,a){this.attributes[k]=a;}}
const box={min:[1e9,1e9,1e9],max:[-1e9,-1e9,-1e9]};function grow(x,y,z){[x,y,z].forEach((v,i)=>{box.min[i]=Math.min(box.min[i],v);box.max[i]=Math.max(box.max[i],v);});}
class Points extends Obj{constructor(g,m){super();this.geometry=g;this.material=m;this.isPoints=true;const a=g.attributes.position.array;for(let i=0;i<a.length;i+=3)grow(a[i],a[i+1],a[i+2]);if(g.attributes.color.count!==g.attributes.position.count)throw Error('color/pos mismatch');}}
class M4{constructor(){this.p=[0,0,0];} makeScale(){return this;} setPosition(x,y,z){this.p=[x,y,z];return this;} makeTranslation(x,y,z){this.p=[x,y,z];return this;}}
class Inst extends Obj{constructor(g,m,n){super();this.count=n;this.isInstancedMesh=true;this.instanceMatrix={};this.instanceColor={};this.set=0;}
  setMatrixAt(i,m){if(i>=this.count)throw Error('instance overflow');if(m.p.some(v=>!Number.isFinite(v)))throw Error('bad matrix');grow(...m.p);this.set++;} setColorAt(i,c){if(!(c instanceof Color))throw Error('setColorAt needs Color');}}
global.THREE={Color,Group:Obj,Points,BufferGeometry:Geo,Float32BufferAttribute:Attr,PointsMaterial:class{},LineSegments:Obj,Line:Obj,LineBasicMaterial:class{},
  BoxGeometry:class{},SphereGeometry:class{},MeshLambertMaterial:class{},InstancedMesh:Inst,Matrix4:M4,AmbientLight:Obj,DirectionalLight:Obj,CanvasTexture:class{}};
global.document={documentElement:{},createElement:()=>({getContext:()=>({beginPath(){},arc(){},fill(){}})})};
global.getComputedStyle=()=>({getPropertyValue:(k)=>({'--kaart':'#ffffff','--ink':'#1c1b18','--ink2':'#67645c','--ink3':'#9a978e','--s1':'#2a6fd6','--s2':'#b8860b','--s3':'#1baf7a','--faint':'#c9c6bd','--h1':'#9fc0ee','--h3':'#0f2f6b','--c1':'#2a78d6','--c2':'#eb6834','--c3':'#1baf7a','--c4':'#eda100'})[k]||'#000000'});
let src=fs.readFileSync('app3d.js','utf8').replace(/\/\* ---------------- stage[\s\S]*$/,'readTheme();global.__V=V;})();');
new Function(src)();
for(const v of __V){for(const mode of ['default','max','min']){const st={};v.params.forEach(p=>st[p.id]=p.type==='check'?(mode!=='default'):(mode==='max'?p.max:mode==='min'?p.min:p.value));
  box.min=[1e9,1e9,1e9];box.max=[-1e9,-1e9,-1e9];const t=Date.now();let o,err='';try{o=v.build(st);}catch(e){err=e.message;}
  let pts=0,inst=0,lab=null;if(o)o.traverse(c=>{if(c.isPoints){pts+=c.geometry.attributes.position.count;if(c.userData&&c.userData.labels)lab=c.userData.labels;}if(c.isInstancedMesh){inst+=c.set;lab=c.userData.labels;}});
  let info='';try{info=lab&&lab.length?v.info(lab[Math.floor(lab.length/2)],st):'(no labels)';}catch(e){info='INFO ERR '+e.message;}
  console.log(v.id.padEnd(9),mode.padEnd(7),err?'ERROR '+err:`pts ${pts} boxes ${inst} ${Date.now()-t}ms box[${box.min.map(Math.round)}..${box.max.map(Math.round)}] ${info}`);}}
