// Bottom-up expression enumeration with dedup on probe vector; meet-in-the-middle at the root.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#define NP 64
static const int64_t PX[NP]={1,1,1,1,1,1,1,1,3,3,3,3,3,3,3,3,5,5,5,5,5,5,5,5,7,7,7,7,7,7,7,7,9,9,9,9,9,9,9,9,11,11,11,11,11,11,11,11,13,13,13,13,13,13,13,13,15,15,15,15,15,15,15,15};
static const int64_t PS[NP]={0,1,2,3,4,5,6,7,0,1,2,3,4,5,6,7,0,1,2,3,4,5,6,7,0,1,2,3,4,5,6,7,0,1,2,3,4,5,6,7,0,1,2,3,4,5,6,7,0,1,2,3,4,5,6,7,0,1,2,3,4,5,6,7};
static const int64_t PY[NP]={1,0,5,4,3,2,1,0,2,1,0,3,2,1,0,3,3,2,1,0,1,0,5,4,0,3,2,1,0,3,2,1,3,2,1,0,1,0,5,4,2,1,0,3,2,1,0,3,1,0,5,4,3,2,1,0,0,3,2,1,0,3,2,1};
#define ND 64
#define LIM 1000000000000LL
typedef struct { int64_t v[NP]; } Vec;
typedef struct { int op; int a,b; int size; } Node; // op: 0 leaf const(a=value) 1 leaf n; >=100 unary; >=200 binary
static Vec *vecs; static Node *nodes; static size_t nv=0, cap=0;
static uint32_t *ht; static size_t hcap;
static int *lvl_start;
static uint64_t hv(const Vec*x){uint64_t h=1469598103934665603ULL;for(int i=0;i<NP;i++){h^=(uint64_t)x->v[i];h*=1099511628211ULL;h^=h>>29;}return h;}
static int find(const Vec*x){uint64_t h=hv(x)&(hcap-1);while(ht[h]){if(!memcmp(&vecs[ht[h]-1],x,sizeof(Vec)))return ht[h]-1;h=(h+1)&(hcap-1);}return -1;}
static int insert(const Vec*x,Node nd){uint64_t h=hv(x)&(hcap-1);while(ht[h]){if(!memcmp(&vecs[ht[h]-1],x,sizeof(Vec)))return -1;h=(h+1)&(hcap-1);}
 if(nv>=cap){fprintf(stderr,"cap\n");exit(1);} vecs[nv]=*x;nodes[nv]=nd;ht[h]=nv+1;return nv++;}
static int64_t isq(int64_t v){if(v<0)return INT64_MIN;int64_t r=(int64_t)sqrtl((long double)v);while(r*r>v)r--;while((r+1)*(r+1)<=v)r++;return r;}
static int64_t dsum(int64_t v){v=llabs(v);int64_t s=0;while(v){s+=v%10;v/=10;}return s;}
static int64_t dprod(int64_t v){v=llabs(v);int64_t s=1;if(!v)return 0;while(v){s*=v%10;v/=10;}return s;}
static int64_t rev(int64_t v){int64_t s=0,a=llabs(v);while(a){s=s*10+a%10;a/=10;}return v<0?-s:s;}
static int64_t popc(int64_t v){return __builtin_popcountll((uint64_t)llabs(v));}
static int64_t ndig(int64_t v){v=llabs(v);int64_t c=1;while(v>=10){c++;v/=10;}return c;}
static const char*UN[]={"isqrt","csqrt","dsum","dprod","rev","popc","ndig","sq","neg","abs","tri","cube"};
#define NUN 12
static int un(int op,int64_t v,int64_t*o){switch(op){
 case 0:{if(v<0)return 0;*o=isq(v);return 1;}
 case 1:{if(v<0)return 0;int64_t r=isq(v);*o=r+(r*r<v);return 1;}
 case 2:*o=dsum(v);return 1; case 3:*o=dprod(v);return 1; case 4:*o=rev(v);return 1;
 case 5:*o=popc(v);return 1; case 6:*o=ndig(v);return 1;
 case 7:{if(llabs(v)>1000000)return 0;*o=v*v;return 1;}
 case 8:*o=-v;return 1; case 9:*o=llabs(v);return 1;
 case 10:{if(llabs(v)>1000000)return 0;*o=v*(v+1)/2;return 1;}
 case 11:{if(llabs(v)>10000)return 0;*o=v*v*v;return 1;}
 }return 0;}
static const char*BN[]={"+","-","*","//","%","max","min","^","gcd"};
#define NBN 9
static int64_t g(int64_t a,int64_t b){a=llabs(a);b=llabs(b);while(b){int64_t t=a%b;a=b;b=t;}return a;}
static int bn(int op,int64_t a,int64_t b,int64_t*o){switch(op){
 case 0:*o=a+b;return llabs(*o)<LIM; case 1:*o=a-b;return llabs(*o)<LIM;
 case 2:{if(llabs(a)>1000000||llabs(b)>1000000)return 0;*o=a*b;return 1;}
 case 3:{if(b<=0)return 0;int64_t q=a/b;if((a%b)!=0&&a<0)q--;*o=q;return 1;}
 case 4:{if(b<=0)return 0;int64_t r=a%b;if(r<0)r+=b;*o=r;return 1;}
 case 5:*o=a>b?a:b;return 1; case 6:*o=a<b?a:b;return 1;
 case 7:{if(b<0||b>4||llabs(a)>10000)return 0;int64_t r=1;for(int i=0;i<b;i++)r*=a;*o=r;return 1;}
 case 8:*o=g(a,b);return 1;
 }return 0;}
static void pr(int i,FILE*f){Node n=nodes[i];if(n.op==0)fprintf(f,"%d",n.a);else if(n.op==1)fprintf(f,"r");else if(n.op==2)fprintf(f,"s");
 else if(n.op<200){fprintf(f,"%s(",UN[n.op-100]);pr(n.a,f);fprintf(f,")");}
 else{fprintf(f,"(");pr(n.a,f);fprintf(f," %s ",BN[n.op-200]);pr(n.b,f);fprintf(f,")");}}
static int hold(const Vec*x){int c=0;for(int i=ND;i<NP;i++)c+=(x->v[i]==PY[i]);return c;}
static int isol(const Vec*x){for(int i=0;i<ND;i++)if(x->v[i]!=PY[i])return 0;return 1;}
int main(int argc,char**argv){int MAXS=atoi(argv[1]);cap=(size_t)atol(argv[2]);hcap=1;while(hcap<cap*2)hcap<<=1;
 vecs=malloc(cap*sizeof(Vec));nodes=malloc(cap*sizeof(Node));ht=calloc(hcap,4);lvl_start=calloc(MAXS+3,sizeof(int));
 Vec x;Node nd;
 for(int i=0;i<NP;i++)x.v[i]=PX[i];nd=(Node){1,0,0,1};insert(&x,nd);
 for(int i=0;i<NP;i++)x.v[i]=PS[i];nd=(Node){2,0,0,1};insert(&x,nd);
 static const int C[]={0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,24,25,30,32,36,40,48,50,60,64,100};
 for(size_t k=0;k<sizeof(C)/sizeof(int);k++){for(int i=0;i<NP;i++)x.v[i]=C[k];nd=(Node){0,C[k],0,1};insert(&x,nd);}
 lvl_start[1]=0;lvl_start[2]=nv;
 long nsol=0;
 for(int s=2;s<=MAXS;s++){
  size_t before=nv;
  // unary over size s-1
  for(int i=lvl_start[s-1];i<lvl_start[s];i++)for(int op=0;op<NUN;op++){int ok=1;for(int j=0;j<NP;j++)if(!un(op,vecs[i].v[j],&x.v[j])){ok=0;break;}
   if(!ok)continue;nd=(Node){100+op,i,0,s};int id=insert(&x,nd);if(id>=0&&isol(&x)){nsol++;printf("SOL size %d hold %d/10 : ",s,hold(&x));pr(id,stdout);printf("\n");}}
  for(int s1=1;s1<=s-2;s1++){int s2=s-1-s1;
   for(int i=lvl_start[s1];i<lvl_start[s1+1];i++)for(int j=lvl_start[s2];j<lvl_start[s2+1];j++)for(int op=0;op<NBN;op++){
    if((op==0||op==2||op==5||op==6||op==8)&&s1>s2)continue; // commutative: one order
    int ok=1;for(int k=0;k<NP;k++)if(!bn(op,vecs[i].v[k],vecs[j].v[k],&x.v[k])){ok=0;break;}
    if(!ok)continue;nd=(Node){200+op,i,j,s};int id=insert(&x,nd);if(id>=0&&isol(&x)){nsol++;printf("SOL size %d hold %d/10 : ",s,hold(&x));pr(id,stdout);printf("\n");}}}
  lvl_start[s+1]=nv;fprintf(stderr,"size %d: %zu new (total %zu), sols %ld\n",s,nv-before,nv,nsol);fflush(stdout);
 }
 // meet in the middle at root for + - * : target T; for each A, look up B on data points only -> need index by data-5 key.
 // Build secondary hash on first ND values.
 size_t h2cap=hcap; uint32_t*h2=calloc(h2cap,4);
 #define H5(v) ({uint64_t h=14695981039346656037ULL;for(int i=0;i<ND;i++){h^=(uint64_t)(v)[i];h*=1099511628211ULL;h^=h>>31;}h;})
 // chain: multiple vecs share same 5-key; store next pointers
 int *nxt=malloc(nv*sizeof(int));
 for(size_t i=0;i<nv;i++){uint64_t h=H5(vecs[i].v)&(h2cap-1);nxt[i]=-1;while(h2[h]){int k=h2[h]-1;int same=1;for(int t=0;t<ND;t++)if(vecs[k].v[t]!=vecs[i].v[t]){same=0;break;}if(same){nxt[i]=nxt[k];nxt[k]=i;goto done;}h=(h+1)&(h2cap-1);}h2[h]=i+1;done:;}
 fprintf(stderr,"root MITM over %zu vectors\n",nv);
 long nmitm=0;
 for(size_t i=0;i<nv;i++){
  for(int op=0;op<3;op++){ // A+B, A-B, A*B  (also B-A covered by iterating all A)
   int64_t key[ND];int ok=1;
   for(int t=0;t<ND;t++){int64_t a=vecs[i].v[t];if(op==0)key[t]=PY[t]-a;else if(op==1)key[t]=a-PY[t];else{if(a==0||PY[t]%a){ok=0;break;}key[t]=PY[t]/a;}}
   if(!ok)continue;
   uint64_t h=H5(key)&(h2cap-1);int head=-1;
   while(h2[h]){int k=h2[h]-1;int same=1;for(int t=0;t<ND;t++)if(vecs[k].v[t]!=key[t]){same=0;break;}if(same){head=k;break;}h=(h+1)&(h2cap-1);}
   for(int k=head;k>=0;k=nxt[k]){
    if((op==0||op==2)&&k<(int)i)continue; // commutative dedup
    int sz=nodes[i].size+nodes[k].size+1; if(sz<=MAXS)continue; // already found
    int hc=0;for(int t=ND;t<NP;t++){int64_t o;if(bn(op,vecs[i].v[t],vecs[k].v[t],&o)&&o==PY[t])hc++;}
    nmitm++;{printf("MITM size %d hold %d/10 : (",sz,hc);pr(i,stdout);printf(" %s ",BN[op]);pr(k,stdout);printf(")\n");}
   }}}
 fprintf(stderr,"mitm solutions %ld\n",nmitm);
 // root passes: unary(A), A//c, A%c, c//A, c%A, A^c for all A, constants c
 long nroot=0;
 for(size_t i=0;i<nv;i++){ int sz=nodes[i].size+1; if(sz<=MAXS) continue;
  for(int op=0;op<NUN;op++){int ok=1;int64_t o;for(int t=0;t<ND;t++){if(!un(op,vecs[i].v[t],&o)||o!=PY[t]){ok=0;break;}}
   if(!ok)continue;int hc=0;for(int t=ND;t<NP;t++)if(un(op,vecs[i].v[t],&o)&&o==PY[t])hc++;nroot++;
   printf("ROOT size %d hold %d/10 : %s(",sz,hc,UN[op]);pr(i,stdout);printf(")\n");}
  for(size_t k=0;k<sizeof(C)/sizeof(int);k++)for(int op=3;op<5;op++)for(int dir=0;dir<2;dir++){int ok=1;int64_t o;
   for(int t=0;t<ND;t++){int64_t a=dir?C[k]:vecs[i].v[t],b=dir?vecs[i].v[t]:C[k];if(!bn(op,a,b,&o)||o!=PY[t]){ok=0;break;}}
   if(!ok)continue;int hc=0;for(int t=ND;t<NP;t++){int64_t a=dir?C[k]:vecs[i].v[t],b=dir?vecs[i].v[t]:C[k];if(bn(op,a,b,&o)&&o==PY[t])hc++;}nroot++;
   if(dir)printf("ROOT size %d hold %d/10 : (%d %s ",sz+1,hc,C[k],BN[op]);else printf("ROOT size %d hold %d/10 : (",sz+1,hc);
   pr(i,stdout);if(dir)printf(")\n");else printf(" %s %d)\n",BN[op],C[k]);}
 }
 fprintf(stderr,"root solutions %ld\n",nroot);

 return 0;}
