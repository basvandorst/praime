#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64;
static u64 *irr[40]; static u64 nirr[40];
static int dg(u64 a){ return 63-__builtin_clzll(a); }
static u64 *sieve_bits(int d){
  u64 cap=1ull<<d, nw=(d>=6)?(cap>>6):1, mask=cap-1;
  u64 *bs=malloc(nw*8); for(u64 i=0;i<nw;i++) bs[i]=~0ull;
  for(int e=1;e<=d/2;e++) for(u64 i=0;i<nirr[e];i++){
    u64 gb=irr[e][i]; int k=d-e; u64 idx=(gb<<k)&mask, cnt=1ull<<k;
    for(u64 s=0;s<cnt;s++){ bs[idx>>6]&=~(1ull<<(idx&63)); if(s+1<cnt){ int j=__builtin_ctzll(s+1); idx^=(gb<<j)&mask; } } }
  return bs;
}
static void build_small(int maxd){
  for(int d=1;d<=maxd;d++){ u64 cap=1ull<<d; u64 *bs=sieve_bits(d); u64 c=0;
    for(u64 l=0;l<cap;l++) c+=(bs[l>>6]>>(l&63))&1; irr[d]=malloc((c?c:1)*8); nirr[d]=0;
    for(u64 l=0;l<cap;l++) if((bs[l>>6]>>(l&63))&1) irr[d][nirr[d]++]=(1ull<<d)|l; free(bs); }
}
static u64 pmod(u64 a,u64 p){ int dp=dg(p); while(a && dg(a)>=dp) a^=p<<(dg(a)-dp); return a; }
static u64 pmul(u64 a,u64 b){ u64 r=0; while(b){ if(b&1) r^=a; b>>=1; a<<=1; } return r; }
static u64 mulmod(u64 a,u64 b,u64 p){ return pmod(pmul(a,b),p); }
static float *makeS(int m){ u64 M=1ull<<m; float *S=malloc(M*4); for(u64 g=0;g<M;g++) S[g]=1;
  for(int e=2;e<=m-1;e++){ float fac=((double)(1L<<e)-1)/((double)(1L<<e)-2); int kmax=m-1-e; u64 cnt=1ull<<(kmax+1);
    for(u64 i=0;i<nirr[e];i++){ u64 P=irr[e][i], g=P; for(u64 s=1;s<cnt;s++){ S[g]*=fac; if(s+1<cnt){ int j=__builtin_ctzll(s+1); g^=P<<j; } } } }
  return S; }
static int mob(int n){ int r=1; for(int q=2;q*q<=n;q++) if(n%q==0){ n/=q; if(n%q==0) return 0; r=-r; } if(n>1) r=-r; return r; }
static long double Icount(int d){ long double s=0; for(int k=1;k<=d;k++) if(d%k==0) s+=mob(k)*ldexpl(1.0L,d/k); return s/d; }
typedef struct { u64 f; int D, nq; u64 q[10]; double phi; int mu; } Mod;
static Mod *mods; static int nm, cap;
static u64 pr[200000]; static int npr;
static void rec(int start,u64 f,int D,int nq,u64 *q,int T){
  if(nq>0){ if(nm==cap){ cap=cap?2*cap:1024; mods=realloc(mods,cap*sizeof(Mod)); } Mod *m=&mods[nm++]; m->f=f; m->D=D; m->nq=nq; m->phi=1; m->mu=(nq&1)?-1:1;
    for(int i=0;i<nq;i++){ m->q[i]=q[i]; m->phi*=(double)((1ull<<dg(q[i]))-1); } }
  for(int i=start;i<npr;i++){ int e=dg(pr[i]); if(D+e>T) break; q[nq]=pr[i]; rec(i+1,pmul(f,pr[i]),D+e,nq+1,q,T); } }
static void fwht_i(int32_t *a,u64 N){ for(u64 h=1;h<N;h<<=1) for(u64 i=0;i<N;i+=2*h) for(u64 j=i;j<i+h;j++){ int32_t x=a[j],y=a[j+h]; a[j]=x+y; a[j+h]=x-y; } }
static void fwht_f(float *a,u64 N){ for(u64 h=1;h<N;h<<=1) for(u64 i=0;i<N;i+=2*h) for(u64 j=i;j<i+h;j++){ float x=a[j],y=a[j+h]; a[j]=x+y; a[j+h]=x-y; } }
int main(int argc,char**argv){
  int n=atoi(argv[1]), T=atoi(argv[2]); const char *afile=argv[3];
  int m=n-2; u64 N=1ull<<m;
  build_small(n/2>m-1?n/2:m-1);
  long double S0=4; for(int d=2;d<=62;d++){ long double q=ldexpl(1.0L,d); S0*=expl(Icount(d)*log1pl(-1.0L/((q-1)*(q-1)))); }
  long double Iexact=Icount(n); double I=(double)Iexact; double base=(double)(Iexact*Iexact/ldexpl(1.0L,n)); double nadm=(double)(N-1);
  u64 *bs=sieve_bits(n); int32_t *W=malloc(N*4); u64 cnt=0;
  for(u64 u=0;u<N;u++){ u64 l=3^(u<<1)^(u<<2); int b=(bs[l>>6]>>(l&63))&1; W[u]=b; cnt+=b; }
  free(bs);
  if((double)cnt!=I){ fprintf(stderr,"count mismatch %llu %.0f\n",(unsigned long long)cnt,I); return 1; }
  fwht_i(W,N);
  float *S=makeS(m);
  FILE *fa=fopen(afile,"rb"); if(!fa){ fprintf(stderr,"no A\n"); return 1; }
  u64 CH=1ull<<20; uint32_t *buf=malloc(CH*4); double sA=0,sE=0,sE2=0,sSA=0,sS2=0,sSE=0,sS=0; double E0=0;
  for(u64 off=0;off<N;off+=CH){ u64 k=(N-off<CH)?N-off:CH; if(fread(buf,4,k,fa)!=k){ fprintf(stderr,"short A\n"); return 1; }
    for(u64 i=0;i<k;i++){ u64 g=off+i; double s=(double)S0*S[g]; double E=buf[i]-base*s;
      if(g==0){ E0=E; continue; }
      sA+=buf[i]; sE+=E; sE2+=E*E; sSA+=s*buf[i]; sS2+=s*s; sSE+=s*E; sS+=s; } }
  fclose(fa); free(buf);
  printf("n %d T %d I %.0f base %.10e S0 %.15Lf\n",n,T,I,base,S0);
  printf("check sumA %.1f I(I-1) %.1f\n",sA,I*(I-1));
  printf("kappa %.8f sumE/base %.6f sumS %.4f sumS2 %.6f sumSE %.6e E0 %.4f\n",sE2/(nadm*base),sE/base,sS,sS2,sSE,E0);
  float c=(float)(base*(double)S0); for(u64 g=0;g<N;g++) S[g]*=c;
  fwht_f(S,N);
  double totE2=0; for(u64 v=0;v<N;v++){ double w=W[v]; double h=w*w-S[v]-E0; totE2+=h*h; }
  printf("parseval allg sumE2 %.6e  direct %.6e\n",totE2/N,sE2);
  npr=0; for(int e=2;e<=T;e++) for(u64 i=0;i<nirr[e];i++) pr[npr++]=irr[e][i];
  u64 qq[10]; rec(0,1,0,0,qq,T);
  uint8_t *mark=calloc(N/8+1,1); u64 coll=0;
  double X2[40]={0},XY[40]={0},Y2[40]={0},X1[40]={0},XC[40]={0},XL[40]={0},HE2[40]={0}; double nv[40]={0};
  u64 c0=(1ull<<n)^3;
  for(int k=0;k<nm;k++){ Mod *md=&mods[k]; u64 f=md->f; int D=md->D; double Mabs=I*md->mu/md->phi; u64 c0f=pmod(c0,f); u64 tt=pmod(6,f);
    for(u64 a=1;a<(1ull<<D);a++){ int cop=1; for(int i=0;i<md->nq;i++) if(pmod(a,md->q[i])==0){ cop=0; break; } if(!cop) continue;
      u64 x=mulmod(a,tt,f), v=0; for(int i=0;i<m;i++){ v|=((x>>(D-1))&1ull)<<i; x<<=1; if(x>>D&1) x^=f; }
      int s=(mulmod(a,c0f,f)>>(D-1))&1; double M=s?-Mabs:Mabs;
      if(mark[v>>3]>>(v&7)&1){ coll++; continue; } mark[v>>3]|=1<<(v&7);
      double w=W[v], dW=w-M, X=2*M*dW, Y=dW*dW+M*M-S[v]-E0;
      X2[D]+=X*X; XY[D]+=X*Y; Y2[D]+=Y*Y; X1[D]+=X; XC[D]+=2*M*dW*dW*dW; XL[D]+=2*M*dW*(M*M-S[v]-E0); HE2[D]+=(w*w-S[v]-E0)*(w*w-S[v]-E0); nv[D]+=1; } }
  printf("moduli %d collisions %llu\n",nm,(unsigned long long)coll);
  double norm=N*nadm*base;
  printf("D nv kapLin cross(2XY) cubic linM2F restMajor(Y2) E0lin\n");
  for(int D=2;D<=T;D++) printf("deg %d %.0f %.8f %.8f %.8f %.8f %.8f %.6e\n",D,nv[D],X2[D]/norm,2*XY[D]/norm,2*XC[D]/norm,2*XL[D]/norm,Y2[D]/norm,X1[D]/N);
  double hz=0; for(int D=2;D<=T;D++) hz+=HE2[D];
  printf("hatE(0)^2/norm %.8f  minor(all non-major, v!=0) %.8f total %.8f\n",((double)W[0]*W[0]-S[0]-E0)*((double)W[0]*W[0]-S[0]-E0)/norm,(totE2-hz-((double)W[0]*W[0]-S[0]-E0)*((double)W[0]*W[0]-S[0]-E0))/norm,totE2/norm);
  return 0;
}
