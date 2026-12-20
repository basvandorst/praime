#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
static u64 *irr[40]; static u64 nirr[40];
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
static int mob(int n){ int r=1; for(int q=2;q*q<=n;q++) if(n%q==0){ n/=q; if(n%q==0) return 0; r=-r; } if(n>1) r=-r; return r; }
static long double Icount(int d){ long double s=0; for(int k=1;k<=d;k++) if(d%k==0) s+=mob(k)*ldexpl(1.0L,d/k); return s/d; }
int main(int argc,char**argv){
  int n=atoi(argv[1]); const char *afile=argv[2]; int m=n-2; u64 N=1ull<<m;
  build_small(m-1);
  long double S0=4; for(int d=2;d<=62;d++){ long double q=ldexpl(1.0L,d); S0*=expl(Icount(d)*log1pl(-1.0L/((q-1)*(q-1)))); }
  double *S=malloc(N*8); for(u64 g=0;g<N;g++) S[g]=(double)S0;
  for(int e=2;e<=m-1;e++){ double fac=((double)(1L<<e)-1)/((double)(1L<<e)-2); int kmax=m-1-e; u64 cnt=1ull<<(kmax+1);
    for(u64 i=0;i<nirr[e];i++){ u64 P=irr[e][i], g=P; for(u64 s=1;s<cnt;s++){ S[g]*=fac; if(s+1<cnt){ int j=__builtin_ctzll(s+1); g^=P<<j; } } } }
  long double I=Icount(n), base=I*I/ldexpl(1.0L,n), nadm=N-1;
  if(argc<3){ long double s2=0; for(u64 g=1;g<N;g++) s2+=(long double)S[g]*S[g]; printf("n %d sumS2 %.10Lf\n",n,s2); return 0; } FILE *fa=fopen(afile,"rb"); u64 CH=1ull<<20; uint32_t *buf=malloc(CH*4);
  unsigned __int128 sA2=0; long double sA=0,sE2=0,sSA=0,sS2=0,sS=0;
  for(u64 off=0;off<N;off+=CH){ u64 k=(N-off<CH)?N-off:CH; if(fread(buf,4,k,fa)!=k){ fprintf(stderr,"short\n"); return 1; }
    for(u64 i=0;i<k;i++){ u64 g=off+i; if(!g) continue; long double s=S[g], a=buf[i], E=a-base*s;
      sA+=a; sA2+=(unsigned __int128)buf[i]*buf[i]; sE2+=E*E; sSA+=s*a; sS2+=s*s; sS+=s; } }
  long double sSE=sSA-base*sS2;
  printf("n %d I %.0Lf base %.12Le nadm %.0Lf sumA %.0Lf sumA2 %.0Lf sumS %.10Lf sumS2 %.10Lf sumSA %.10Le sumSE %.10Le kappa %.10Lf kappa_sr %.6Lf\n",
    n,I,base,nadm,sA,(long double)sA2,sS,sS2,sSA,sSE,sE2/(nadm*base),ldexpl(1.0L,n)*(sSA/(base*sS2)-1));
  return 0; }
