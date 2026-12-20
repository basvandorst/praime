/* Ronde 22, idee 9: tweede-orde-komeet tot 10^7: R(2n) = #{(m, m') oneven semipriemen, m + m' = 2n} via FFT-convolutie (complex, radix-2, 2^24).
   Variant A: m = p·q met p < q oneven priem; variant B: ook kwadraten p² (p oneven priem).  gcc -O2 -o code/r22_09_komeet1e7 code/r22_09_komeet1e7.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <time.h>
#define LIM 10000000
#define NFFT (1<<24)
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static void fft(double complex *a, int n, int inv){
  for(int i=1,j=0;i<n;i++){ int bit=n>>1; for(;j&bit;bit>>=1) j^=bit; j^=bit; if(i<j){ double complex t=a[i]; a[i]=a[j]; a[j]=t; } }
  for(int len=2;len<=n;len<<=1){ double ang=2*M_PI/len*(inv?-1:1); double complex wl=cos(ang)+I*sin(ang);
    for(int i=0;i<n;i+=len){ double complex w=1; for(int j=0;j<len/2;j++){ double complex u=a[i+j], v=a[i+j+len/2]*w; a[i+j]=u+v; a[i+j+len/2]=u-v; w*=wl; } } }
  if(inv) for(int i=0;i<n;i++) a[i]/=n;
}
static unsigned char *omega; /* aantal priemfactoren met multipliciteit, oneven n; 255 = priem */
int main(){
  double t0=now();
  /* zeef: kleinste priemfactor via Omega-telling */
  unsigned char *Om = calloc(LIM+1,1); unsigned char *isp = malloc(LIM+1); memset(isp,1,LIM+1); isp[0]=isp[1]=0;
  for(long i=2;i<=LIM;i++){ if(!isp[i]) continue; for(long j=2*i;j<=LIM;j+=i) isp[j]=0; for(long pk=i; pk<=LIM; pk*=i) for(long j=pk;j<=LIM;j+=pk) Om[j]++; }
  /* indicator per oneven m: index (m-1)/2 */
  double complex *A = malloc(sizeof(double complex)*NFFT); if(!A){ printf("geen geheugen\n"); return 1; }
  for(int var=0; var<2; var++){
    memset(A,0,sizeof(double complex)*NFFT); long cnt=0; long cnt3[3]={0}, cnt5[5]={0}, cnt7[7]={0};
    for(long m=9;m<=LIM;m+=2){ int ok = (Om[m]==2) && (var==1 || !( (long)sqrt((double)m)*(long)sqrt((double)m)==m || ((long)sqrt((double)m)+1)*((long)sqrt((double)m)+1)==m )); if(ok){ A[(m-1)/2]=1; cnt++; cnt3[m%3]++; cnt5[m%5]++; cnt7[m%7]++; } }
    double t1=now(); fft(A,NFFT,0); for(long i=0;i<NFFT;i++) A[i]*=A[i]; fft(A,NFFT,1); double tf=now()-t1;
    printf("\n=== variant %s: %ld oneven semipriemen ≤ %d; FFT-convolutie %.1f s\n", var? "B (p·q én p²)":"A (p<q)", cnt, LIM, tf);
    /* R(2n): geordende paren met i+j = k, m+m' = 2k+2 = 2n -> k = n-1; ongeordend m <= m': (R + [n semipriem])/2 */
    long exc=0; long lastexc=0; char buf[4000]; int bl=0;
    for(long n=2; n<=LIM/2; n++){ long k=n-1;   /* alleen 2n <= LIM: daar is R(2n) exact (alle m <= 2n <= LIM geteld) */ long R = (long)llround(creal(A[k])); long d = (n%2==1 && A[(n-1)/2]!=0 && n<=LIM)? 0:0; /* d bepaald hieronder */
      /* zelf-paar m = m' = n: alleen als n oneven semipriem; indicator is overschreven door de convolutie, dus herbereken */
      int nsp = (n%2==1 && n>=9 && Om[n]==2 && (var==1 || ((long)sqrt((double)n)*(long)sqrt((double)n)!=n)));
      long Ru = (R + nsp)/2;
      if(Ru==0){ exc++; lastexc=2*n; if(bl<3900) bl+=sprintf(buf+bl,"%ld ",2*n); } }
    printf("even getallen 2n ≤ %d zonder schrijfwijze m + m' (m ≤ m'): %ld; grootste %ld\n  lijst: %s\n", LIM, exc, lastexc, buf);
    /* min R per decade-band en gemiddelde per restklasse */
    printf("band 2n            minR (bij 2n)     gem R     | R-aandeel 2n mod 3: 0,1,2 (verwacht uit klassenfracties) | mod 5 verhouding max/min (verw.) | mod 7 max/min (verw.)\n");
    long bands[][2]={{1000,2000},{10000,20000},{100000,200000},{1000000,2000000},{3000000,4000000},{5000000,10000000}};
    /* klassenfracties f_r mod l en verwachte relatieve kolomhoogte h_c = l * sum_{r1+r2=c} f_r1 f_r2 */
    double f3[3],f5[5],f7[7]; for(int r=0;r<3;r++) f3[r]=(double)cnt3[r]/cnt; for(int r=0;r<5;r++) f5[r]=(double)cnt5[r]/cnt; for(int r=0;r<7;r++) f7[r]=(double)cnt7[r]/cnt;
    double h3[3]={0},h5[5]={0},h7[7]={0};
    for(int a=0;a<3;a++)for(int b=0;b<3;b++) h3[(a+b)%3]+=3*f3[a]*f3[b];
    for(int a=0;a<5;a++)for(int b=0;b<5;b++) h5[(a+b)%5]+=5*f5[a]*f5[b];
    for(int a=0;a<7;a++)for(int b=0;b<7;b++) h7[(a+b)%7]+=7*f7[a]*f7[b];
    printf("  klassenfracties mod 3: %.3f %.3f %.3f ; mod 5: %.3f %.3f %.3f %.3f %.3f ; mod 7: %.3f %.3f %.3f %.3f %.3f %.3f %.3f\n", f3[0],f3[1],f3[2], f5[0],f5[1],f5[2],f5[3],f5[4], f7[0],f7[1],f7[2],f7[3],f7[4],f7[5],f7[6]);
    for(int b=0;b<6;b++){ long lo=bands[b][0], hi=bands[b][1]; if(hi>LIM) hi=LIM; if(lo>=hi) continue;
      double minR=1e18; long argmin=0; double sum=0; long cntb=0; double s3[3]={0}; long c3[3]={0}; double s5[5]={0}; long c5[5]={0}; double s7[7]={0}; long c7[7]={0};
      for(long n2=lo+(lo&1); n2<hi; n2+=2){ long n=n2/2; long k=n-1; long R=(long)llround(creal(A[k]));
        int nsp = (n%2==1 && n>=9 && n<=LIM && Om[n]==2 && (var==1 || ((long)sqrt((double)n)*(long)sqrt((double)n)!=n)));
        double Ru=(R+nsp)/2.0; if(Ru<minR){ minR=Ru; argmin=n2; } sum+=Ru; cntb++;
        s3[n2%3]+=Ru; c3[n2%3]++; s5[n2%5]+=Ru; c5[n2%5]++; s7[n2%7]+=Ru; c7[n2%7]++; }
      double gem=sum/cntb; double a3[3]; for(int r=0;r<3;r++) a3[r]=s3[r]/c3[r]/gem;
      double mx5=0,mn5=1e9; for(int r=0;r<5;r++){ double v=s5[r]/c5[r]/gem; if(v>mx5) mx5=v; if(v<mn5) mn5=v; }
      double mx7=0,mn7=1e9; for(int r=0;r<7;r++){ double v=s7[r]/c7[r]/gem; if(v>mx7) mx7=v; if(v<mn7) mn7=v; }
      double hx5=0,hn5=1e9; for(int r=0;r<5;r++){ if(h5[r]>hx5) hx5=h5[r]; if(h5[r]<hn5) hn5=h5[r]; }
      double hx7=0,hn7=1e9; for(int r=0;r<7;r++){ if(h7[r]>hx7) hx7=h7[r]; if(h7[r]<hn7) hn7=h7[r]; }
      printf("  %8ld-%-8ld  %8.0f (%ld)  %9.1f | %.3f %.3f %.3f (%.3f %.3f %.3f) | %.3f (%.3f) | %.3f (%.3f)\n", lo, hi, minR, argmin, gem, a3[0],a3[1],a3[2], h3[0],h3[1],h3[2], mx5/mn5, hx5/hn5, mx7/mn7, hx7/hn7);
    }
    /* heuristiek: R(2n) ~ 2n·rho(n)^2 met rho de dichtheid per geheel getal; gemeten verhouding bij een paar n */
    long chk[]={100000,1000000,2500000,4900000};
    printf("  R(2n) tegen 2·n·ρ(n)² (ρ = dichtheid per geheel getal in [0,9n;1,1n]; 2n ≤ 10^7 exact):");
    for(int c=0;c<4;c++){ long n=chk[c]; long lo=(long)(0.9*n), hi=(long)(1.1*n); long cc=0; for(long m=lo|1;m<=hi;m+=2){ if(m>=9 && Om[m]==2 && (var==1 || ((long)sqrt((double)m)*(long)sqrt((double)m)!=m))) cc++; } double rho=(double)cc/(hi-lo);
      double sum=0; int cn=0; for(long n2=2*n-200; n2<=2*n+200; n2+=2){ long nn=n2/2; long R=(long)llround(creal(A[nn-1])); int nsp=(nn%2==1 && Om[nn]==2 && (var==1 || ((long)sqrt((double)nn)*(long)sqrt((double)nn)!=nn))); sum+=(R+nsp)/2.0; cn++; }
      printf("  2n=%ld: R=%.0f, 2nρ²=%.0f, verh. %.3f;", 2*n, sum/cn, 2.0*n*rho*rho, (sum/cn)/(2.0*n*rho*rho)); }
    printf("\n");
  }
  printf("\ntijd %.1f s\n", now()-t0);
  return 0;
}
