#include "common.h"
static int degp(u64 a){ return 63-__builtin_clzll(a); }
static u64 pmodp(u64 a,u64 p){ int dp=degp(p); while(a && degp(a)>=dp) a^=p<<(degp(a)-dp); return a; }
static u64 pmulp(u64 a,u64 b){ u64 r=0; while(b){ if(b&1) r^=a; b>>=1; a<<=1; } return r; }
static u64 *loadP(const char *dir,int n,u64 *cnt){ u64 M=1ull<<(n-2); char fn[256]; snprintf(fn,256,"%s/D_%d.bin",dir,n); FILE*f=fopen(fn,"rb");
  uint32_t *bits=malloc((M+31)/32*4); if(!f||fread(bits,4,(M+31)/32,f)!=(M+31)/32){fprintf(stderr,"D %d\n",n);exit(1);} fclose(f);
  u64 c=0; for(u64 u=0;u<M;u++) if(bits[u>>5]>>(u&31)&1) c++; u64 *P=malloc(c*8); c=0;
  for(u64 u=0;u<M;u++) if(bits[u>>5]>>(u&31)&1) P[c++]=(1ull<<n)^3^(u<<1)^(u<<2); free(bits); *cnt=c; return P; }
typedef struct { u64 f; int D; int nq; int qi[8]; double w,phi; int nsub; int sk[256]; double sc[256]; } Mod;
static Mod *mods; static int nm;
static u64 pr[4000]; static int npr;
static void rec(int start,u64 f,int D,int nq,int *qi,int T){
  if(nq>0){ Mod *m=&mods[nm++]; m->f=f; m->D=D; m->nq=nq; m->w=1; m->phi=1; for(int i=0;i<nq;i++){ m->qi[i]=qi[i]; double s=(double)(1ull<<degp(pr[qi[i]])); m->w/=s-2; m->phi*=s-1; } }
  for(int i=start;i<npr;i++){ int e=degp(pr[i]); if(D+e>T) continue; qi[nq]=i; rec(i+1,pmulp(f,pr[i]),D+e,nq+1,qi,T); } }
static int findmod(u64 f){ for(int j=0;j<nm;j++) if(mods[j].f==f) return j; return -1; }
int main(int argc,char**argv){ const char *dd=argv[1], *ad=argv[2]; int n=atoi(argv[3]), T=atoi(argv[4]), mrange=atoi(argv[5]); const char *out=argv[6];
  build_small(n-3); mods=malloc(sizeof(Mod)*4000);
  for(int e=2;e<=T;e++) for(u64 i=0;i<nirr[e];i++) pr[npr++]=irrlist[e][i];
  int qi[8]; rec(0,1,0,0,qi,T);
  for(int k=0;k<nm;k++){ Mod *m=&mods[k]; m->nsub=0; for(int sub=1;sub<(1<<m->nq);sub++){ u64 fp=1; double ph=1; for(int i=0;i<m->nq;i++) if(sub>>i&1){ fp=pmulp(fp,pr[m->qi[i]]); ph*=(double)((1ull<<degp(pr[m->qi[i]]))-1); }
      int sgn=((m->nq-__builtin_popcount(sub))&1)?-1:1; m->sk[m->nsub]=findmod(fp); m->sc[m->nsub]=sgn*ph*(((m->nq)&1)?-1:1)*m->w; m->nsub++; } }
  fprintf(stderr,"moduli %d\n",nm);
  u64 I; u64 *P=loadP(dd,n,&I); float **N=malloc(nm*sizeof(float*));
  for(int k=0;k<nm;k++) N[k]=calloc(1ull<<mods[k].D,4);
  for(u64 i=0;i<I;i++) for(int k=0;k<nm;k++) N[k][pmodp(P[i],mods[k].f)]+=1;
  free(P);
  for(int k=0;k<nm;k++){ double mu=(double)I/mods[k].phi; for(u64 x=0;x<(1ull<<mods[k].D);x++) N[k][x]-=mu; }
  u64 Mr=1ull<<(mrange-2); float *S=makeS(n-2);
  double sumS=0; u64 M=1ull<<(n-2); for(u64 g=1;g<M;g++) sumS+=S[g]; double c=(double)I*(I-1)/sumS;
  FILE *fo=fopen(out,"wb"); float *buf=malloc((T+1)*4); u64 *pp=malloc(nm*8); 
  for(u64 g=0;g<Mr;g++){ for(int d=0;d<=T;d++) buf[d]=0;
    if(g){ u64 h=pmulp(g,6); double pre=2*sqrt(c*S[g])/(double)I;
      static u64 hr[4000]; for(int i=0;i<npr;i++) hr[i]=pmodp(h,pr[i]);
      for(int k=0;k<nm;k++){ Mod *m=&mods[k]; int ok=1; for(int i=0;i<m->nq;i++) if(!hr[m->qi[i]]){ok=0;break;} if(!ok) continue;
        double L=0; for(int s=0;s<m->nsub;s++){ int kk=m->sk[s]; L+=m->sc[s]*N[kk][pmodp(h,mods[kk].f)]; }
        buf[m->D]+=pre*L; } }
    fwrite(buf,4,T+1,fo); }
  fclose(fo); return 0; }
