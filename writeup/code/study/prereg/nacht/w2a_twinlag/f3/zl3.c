#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef unsigned long long u64;
typedef long double complex lc;
static int K, NMIN, NMAX, DMIN=0; static u64 P3[40];
static int np; static unsigned char pq[4000][16]; static int pdeg[4000]; static int *logt[4000]; static u64 ordp[4000];
static void dig(u64 x,unsigned char *d,int n){ for(int i=0;i<n;i++){ d[i]=x%3; x/=3; } }
static u64 undig(unsigned char *d,int n){ u64 x=0; for(int i=n-1;i>=0;i--) x=x*3+d[i]; return x; }
static void pmodd(unsigned char *a,int da,unsigned char *q,int e){ for(int i=da;i>=e;i--){ int c=a[i]; if(!c) continue; for(int j=0;j<=e;j++) a[i-e+j]=(a[i-e+j]+3*3-c*q[j])%3; } }
static u64 mulmod(u64 x,u64 y,unsigned char *q,int e){ unsigned char a[40]={0},b[16],c[16]; dig(x,b,e); dig(y,c,e);
  for(int i=0;i<e;i++) if(b[i]) for(int j=0;j<e;j++) a[i+j]=(a[i+j]+b[i]*c[j])%3; pmodd(a,2*e-2,q,e); return undig(a,e); }
static int isirr(unsigned char *q,int e){ for(int k=0;k<np && 2*pdeg[k]<=e;k++){ unsigned char a[40]; memcpy(a,q,e+1); pmodd(a,e,pq[k],pdeg[k]); int z=1; for(int i=0;i<pdeg[k];i++) if(a[i]) z=0; if(z) return 0; } return 1; }
static int mobius(int n){ int r=1; for(int q=2;q*q<=n;q++) if(n%q==0){ n/=q; if(n%q==0) return 0; r=-r; } if(n>1) r=-r; return r; }
static u64 gcdu(u64 a,u64 b){ while(b){ u64 t=a%b; a=b; b=t; } return a; }
static void build_primes(void){
  np=0;
  for(int e=1;e<=K;e++) for(u64 x=0;x<P3[e];x++){ unsigned char q[16]; dig(x,q,e); q[e]=1; if(e==1||isirr(q,e)){ memcpy(pq[np],q,e+1); pdeg[np]=e; np++; } }
  int w=0; for(int k=0;k<np;k++) if(pdeg[k]>=2){ memmove(pq[w],pq[k],16); pdeg[w]=pdeg[k]; w++; } np=w;
  for(int i=0;i<np;i++){ int e=pdeg[i]; u64 N=P3[e]-1; logt[i]=malloc(P3[e]*sizeof(int)); ordp[i]=N;
    for(u64 g=3;;g++){ u64 x=1; u64 l; int ok=1; for(l=1;l<=N;l++){ x=mulmod(x,g,pq[i],e); if(x==1) break; } if(l!=N) ok=0; if(ok){ x=1; for(l=0;l<N;l++){ logt[i][x]=(int)l; x=mulmod(x,g,pq[i],e); } break; } } }
}
static void do_modulus(int *idx,int r,int D){
  u64 Nf[12], Lc=1, Phi=1; for(int i=0;i<r;i++){ Nf[i]=ordp[idx[i]]; Phi*=Nf[i]; Lc=Lc/gcdu(Lc,Nf[i])*Nf[i]; }
  long double *ct=malloc(Lc*sizeof(long double)), *st=malloc(Lc*sizeof(long double));
  for(u64 p=0;p<Lc;p++){ ct[p]=cosl(2*3.14159265358979323846264338327950288L*(long double)p/Lc); st[p]=sinl(2*3.14159265358979323846264338327950288L*(long double)p/Lc); }
  long double *cr=calloc(Phi*D,sizeof(long double)), *ci=calloc(Phi*D,sizeof(long double)); u64 a[12], fac[12]; for(int i=0;i<r;i++) fac[i]=Lc/Nf[i];
  for(int k=0;k<D;k++) for(u64 x=0;x<P3[k];x++){ unsigned char m[40]; dig(x,m,k); m[k]=1; int skip=0;
    for(int i=0;i<r;i++){ int e=pdeg[idx[i]]; unsigned char t[40]; memset(t,0,sizeof t); memcpy(t,m,k+1); if(k>=e) pmodd(t,k,pq[idx[i]],e); u64 res=undig(t,e); if(!res){ skip=1; break; } a[i]=((u64)logt[idx[i]][res]*fac[i])%Lc; }
    if(skip) continue; u64 j[12]={0}, p=0;
    for(u64 c=0;c<Phi;c++){ cr[c*D+k]+=ct[p]; ci[c*D+k]+=st[p]; for(int i=0;i<r;i++){ j[i]++; p+=a[i]; if(p>=Lc) p-=Lc; if(j[i]<Nf[i]) break; j[i]=0; p=(p+Lc-(Nf[i]*a[i])%Lc)%Lc; } } }
  lc *psi=malloc(Phi*(NMAX+1)*sizeof(lc));
  for(int m=0;m<=NMAX;m++){ long double v=powl(3.0L,m); for(int i=0;i<r;i++) if(m%pdeg[idx[i]]==0) v-=pdeg[idx[i]]; psi[m]=v; }
  for(u64 c=1;c<Phi;c++){ lc cv[16]; for(int k=0;k<D;k++) cv[k]=cr[c*D+k]+I*ci[c*D+k]; lc *ps=psi+c*(NMAX+1); ps[0]=0;
    for(int m=1;m<=NMAX;m++){ lc s=(m<D)?m*cv[m]:0; for(int i=1;i<m && i<D;i++) s-=cv[i]*ps[m-i]; ps[m]=s; } }
  int NN=NMAX-NMIN+1; long double Ce[64][6], Co[64][6]; memset(Ce,0,sizeof Ce); memset(Co,0,sizeof Co); u64 ne=0,no=0; lc pin[64];
  for(u64 c=1;c<Phi;c++){ u64 e[12], t=c; int prim=1, par=0; for(int i=0;i<r;i++){ e[i]=t%Nf[i]; t/=Nf[i]; if(!e[i]) prim=0; par+=e[i]&1; }
    if(!prim) continue; int even=!(par&1); if(even) ne++; else no++;
    for(int n=NMIN;n<=NMAX;n++){ lc s=0; for(int jj=1;jj<=n;jj++){ if(n%jj) continue; int mu=mobius(jj); if(!mu) continue;
        u64 cc=0, mul=1; for(int i=0;i<r;i++){ cc+=((e[i]*jj)%Nf[i])*mul; mul*=Nf[i]; } s+=mu*psi[cc*(NMAX+1)+n/jj]; } pin[n-NMIN]=s/n; }
    for(int x=0;x<NN;x++) for(int l=0;l<=5 && x+l<NN;l++){ long double v=creall(pin[x]*conjl(pin[x+l])); if(even) Ce[x][l]+=v; else Co[x][l]+=v; } }
  printf("%d %llu %llu %llu %d",D,Phi,ne,no,r); for(int i=0;i<r;i++) printf(" %d",pdeg[idx[i]]); printf(" |");
  for(int x=0;x<NN;x++) for(int l=0;l<=5;l++) printf(" %.10Le",(x+l<NN)?Ce[x][l]:0.0L); printf(" |");
  for(int x=0;x<NN;x++) for(int l=0;l<=5;l++) printf(" %.10Le",(x+l<NN)?Co[x][l]:0.0L); printf("\n"); fflush(stdout);
  free(ct); free(st); free(cr); free(ci); free(psi); }
static void rec(int start,int *idx,int r,int D){ if(r>0 && D>=DMIN) do_modulus(idx,r,D);
  for(int i=start;i<np;i++){ if(D+pdeg[i]>K) continue; idx[r]=i; rec(i+1,idx,r+1,D+pdeg[i]); } }
int main(int argc,char**argv){ K=atoi(argv[1]); NMIN=atoi(argv[2]); NMAX=atoi(argv[3]); if(argc>4) DMIN=atoi(argv[4]); P3[0]=1; for(int i=1;i<40;i++) P3[i]=P3[i-1]*3;
  build_primes(); fprintf(stderr,"primes %d\n",np); int idx[16]; rec(0,idx,0,0); return 0; }
