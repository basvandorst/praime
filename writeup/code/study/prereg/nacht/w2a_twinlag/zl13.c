#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef unsigned long long u64;
typedef long double complex lc;
static int K, NMIN, NMAX, MAXLAG=3, DMIN=0;
static u64 prm[2000]; static int pdeg[2000], np;
static int *logt[2000]; static u64 ordp[2000];
static int deg(u64 a){ return 63-__builtin_clzll(a); }
static u64 pmod(u64 a,u64 p){ int dp=deg(p); while(a && deg(a)>=dp) a^=p<<(deg(a)-dp); return a; }
static u64 mulmod(u64 a,u64 b,u64 p){ u64 r=0; while(b){ if(b&1) r^=a; b>>=1; a<<=1; if(a>>deg(p)&1) a^=p; } return r; }
static u64 powmod(u64 a,u64 e,u64 p){ u64 r=1; while(e){ if(e&1) r=mulmod(r,a,p); a=mulmod(a,a,p); e>>=1; } return r; }
static int mobius(int n){ int r=1; for(int q=2;q*q<=n;q++) if(n%q==0){ n/=q; if(n%q==0) return 0; r=-r; } if(n>1) r=-r; return r; }
static void build_primes(void){
  np=0;
  for(int e=2;e<=K;e++) for(u64 f=1ull<<e; f<(2ull<<e); f++){
    int ok=1; for(int i=0;i<np && 2*pdeg[i]<=e;i++) if(pmod(f,prm[i])==0){ ok=0; break; }
    if(ok && pmod(f,2)==0) ok=0;
    if(ok && pmod(f,3)==0) ok=0;
    if(ok){ prm[np]=f; pdeg[np]=e; np++; }
  }
  for(int i=0;i<np;i++){
    u64 N=(1ull<<pdeg[i])-1, g;
    for(g=2;;g++){ int good=1; u64 m=N; for(u64 q=2;q<=m;q++) if(m%q==0){ if(powmod(g,N/q,prm[i])==1) good=0; while(m%q==0) m/=q; } if(good) break; }
    logt[i]=malloc((N+1)*sizeof(int)); u64 x=1;
    for(u64 l=0;l<N;l++){ logt[i][x]=(int)l; x=mulmod(x,g,prm[i]); }
    ordp[i]=N;
  }
}
static u64 gcdu(u64 a,u64 b){ while(b){ u64 t=a%b; a=b; b=t; } return a; }
static void do_modulus(int *idx,int r,u64 d,int D){
  u64 Nf[12], Lc=1, Phi=1;
  for(int i=0;i<r;i++){ Nf[i]=ordp[idx[i]]; Phi*=Nf[i]; Lc=Lc/gcdu(Lc,Nf[i])*Nf[i]; }
  long double *ct=malloc(Lc*sizeof(long double)), *st=malloc(Lc*sizeof(long double));
  for(u64 p=0;p<Lc;p++){ ct[p]=cosl(2*3.14159265358979323846264338327950288L*(long double)p/Lc); st[p]=sinl(2*3.14159265358979323846264338327950288L*(long double)p/Lc); }
  long double *cr=calloc(Phi*D,sizeof(long double)), *ci=calloc(Phi*D,sizeof(long double));
  u64 a[12], fac[12]; for(int i=0;i<r;i++) fac[i]=Lc/Nf[i];
  for(u64 f=1; f<(1ull<<D); f++){
    int k=deg(f), skip=0;
    for(int i=0;i<r;i++){ u64 res=pmod(f,prm[idx[i]]); if(!res){ skip=1; break; } a[i]=((u64)logt[idx[i]][res]*fac[i])%Lc; }
    if(skip) continue;
    u64 j[12]={0}, p=0;
    for(u64 c=0;c<Phi;c++){
      cr[c*D+k]+=ct[p]; ci[c*D+k]+=st[p];
      for(int i=0;i<r;i++){ j[i]++; p+=a[i]; if(p>=Lc) p-=Lc; if(j[i]<Nf[i]) break; j[i]=0; p=(p+Lc-(Nf[i]*a[i])%Lc)%Lc; }
    }
  }
  lc *psi=malloc(Phi*(NMAX+1)*sizeof(lc));
  for(int m=0;m<=NMAX;m++){ long double v=ldexpl(1.0L,m); for(int i=0;i<r;i++) if(m%pdeg[idx[i]]==0) v-=pdeg[idx[i]]; psi[m]=v; }
  for(u64 c=1;c<Phi;c++){
    lc cv[16]; for(int k=0;k<D;k++) cv[k]=cr[c*D+k]+I*ci[c*D+k];
    lc *ps=psi+c*(NMAX+1); ps[0]=0;
    for(int m=1;m<=NMAX;m++){ lc s=(m<D)?m*cv[m]:0; for(int i=1;i<m && i<D;i++) s-=cv[i]*ps[m-i]; ps[m]=s; }
  }
  int NN=NMAX-NMIN+1; long double C[64][4]; memset(C,0,sizeof C); long double S1[4]={0}; u64 nprim=0;
  lc pin[64];
  for(u64 c=1;c<Phi;c++){
    u64 e[12], t=c; int prim=1; for(int i=0;i<r;i++){ e[i]=t%Nf[i]; t/=Nf[i]; if(!e[i]) prim=0; }
    if(!prim) continue; nprim++;
    for(int n=NMIN;n<=NMAX;n++){ lc s=0;
      for(int jj=1;jj<=n;jj++){ if(n%jj) continue; int mu=mobius(jj); if(!mu) continue;
        u64 cc=0, mul=1; for(int i=0;i<r;i++){ cc+=((e[i]*jj)%Nf[i])*mul; mul*=Nf[i]; }
        s+=mu*psi[cc*(NMAX+1)+n/jj]; }
      pin[n-NMIN]=s/n; }
    for(int x=0;x<NN;x++) for(int l=0;l<=MAXLAG && x+l<NN;l++) C[x][l]+=creall(pin[x]*conjl(pin[x+l]));
    for(int m=1;m<=3 && m<=NMAX;m++) S1[m]+=creall(psi[c*(NMAX+1)+m]);
  }
  printf("%llu %d %llu %llu %d",d,D,Phi,nprim,r);
  for(int i=0;i<r;i++) printf(" %d",pdeg[idx[i]]);
  printf(" |");
  for(int m=1;m<=3;m++) printf(" %.6Lf",S1[m]);
  printf(" |");
  for(int x=0;x<NN;x++) for(int l=0;l<=MAXLAG;l++) printf(" %.12Le",(x+l<NN)?C[x][l]:0.0L);
  printf("\n"); fflush(stdout);
  free(ct); free(st); free(cr); free(ci); free(psi);
}
static void rec(int start,int *idx,int r,u64 d,int D){
  if(r>0 && D>=DMIN) do_modulus(idx,r,d,D);
  for(int i=start;i<np;i++){ if(D+pdeg[i]>K) continue; u64 nd=0; u64 a=d?d:1, b=prm[i];
    while(b){ if(b&1) nd^=a; b>>=1; a<<=1; }
    idx[r]=i; rec(i+1,idx,r+1,nd,D+pdeg[i]); }
}
int main(int argc,char**argv){
  K=atoi(argv[1]); NMIN=atoi(argv[2]); NMAX=atoi(argv[3]); if(argc>4) DMIN=atoi(argv[4]);
  build_primes(); fprintf(stderr,"primes %d\n",np);
  int idx[16]; rec(0,idx,0,0,0); return 0;
}
