/* Ronde 23, idee 9: Chen-komeet. R_c(2n) = #{2n = r + m : r oneven priem, m oneven semipriem p·q (p<q)} tot 10^7 via FFT-convolutie (2^24),
   naast de Goldbach-komeet R_G (priem + priem, r <= r') en de tweede-orde-komeet R_2 (semipriem + semipriem, m <= m') uit ronde 22.9.
   Chen (1973): elk voldoende groot even getal is priem + P2 (priem of product van twee priemen) — bekende stelling; hier de telling en de banden.
   Gemengde heuristiek voor de banden mod l: h_c = l * sum_{r1+r2 = c} g_{r1} f_{r2} met g = klassenfracties van priemen (0 voor klasse 0), f = die van semipriemen.
   gcc -O2 -o code/r23_09_chen code/r23_09_chen.c -lm */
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
  if(inv) for(int i=0;i<n;i++) a[i]/=n; }
static unsigned char *Om, *isp;
static int is_semi(long m){ if(m<9||!(m&1)||Om[m]!=2) return 0; long s=(long)sqrt((double)m); if(s*s==m||(s+1)*(s+1)==m) return 0; return 1; }
static int is_opr(long r){ return r>2 && (r&1) && isp[r]; }
/* statistiek van een komeet R(k) (geordende telling in A[k] met k = n-1 voor 2n), zelfpaar-correctie via functie self(n) */
static void stats(double complex *A, const char *naam, int (*self)(long), int ordered_both_same, double *frac1, double *frac2, int l1, int l2){
  /* R voor 2n: geordende paren (x,y) met x+y = 2n; als beide verzamelingen gelijk zijn: ongeordend = (R + [n in set])/2 */
  long exc=0, lastexc=0; char buf[4000]; int bl=0;
  for(long n=2;n<=LIM/2;n++){ long R=(long)llround(creal(A[n-1])); double Ru = ordered_both_same ? (R + (self? self(n):0))/2.0 : R; if(Ru==0){ exc++; lastexc=2*n; if(bl<3900) bl+=sprintf(buf+bl,"%ld ",2*n); } }
  printf("\n=== %s: even 2n <= %d zonder schrijfwijze: %ld; grootste %ld\n  lijst: %s\n", naam, LIM, exc, lastexc, buf);
  long bands[][2]={{1000,2000},{10000,20000},{100000,200000},{1000000,2000000},{5000000,10000000}};
  printf("  band 2n            minR (bij 2n)    gem R    | mod %d: aandeel per klasse (verwacht) | mod %d: max/min (verwacht)\n", l1, l2);
  /* verwachte relatieve hoogte uit klassenfracties */
  double h1[16]={0}, h2[16]={0};
  for(int a=0;a<l1;a++) for(int b=0;b<l1;b++) h1[(a+b)%l1]+= l1*frac1[a]*frac1[16+b];
  for(int a=0;a<l2;a++) for(int b=0;b<l2;b++) h2[(a+b)%l2]+= l2*frac2[a]*frac2[16+b];
  for(int bi=0;bi<5;bi++){ long lo=bands[bi][0], hi=bands[bi][1]; double minR=1e18; long arg=0, cnt=0; double sum=0; double s1[16]={0}; long c1[16]={0}; double s2[16]={0}; long c2[16]={0};
    for(long n2=lo+(lo&1); n2<hi; n2+=2){ long n=n2/2; long R=(long)llround(creal(A[n-1])); double Ru = ordered_both_same ? (R + (self? self(n):0))/2.0 : R; if(Ru<minR){minR=Ru; arg=n2;} sum+=Ru; cnt++; s1[n2%l1]+=Ru; c1[n2%l1]++; s2[n2%l2]+=Ru; c2[n2%l2]++; }
    double gem=sum/cnt; char b1[200]; int p=0; for(int r=0;r<l1;r++) p+=sprintf(b1+p,"%.3f ",s1[r]/c1[r]/gem); p+=sprintf(b1+p,"("); for(int r=0;r<l1;r++) p+=sprintf(b1+p,"%.3f ",h1[r]); sprintf(b1+p,")");
    double mx=0,mn=1e9,hx=0,hn=1e9; for(int r=0;r<l2;r++){ double v=s2[r]/c2[r]/gem; if(v>mx)mx=v; if(v<mn)mn=v; if(h2[r]>hx)hx=h2[r]; if(h2[r]<hn)hn=h2[r]; }
    printf("  %8ld-%-8ld %8.0f (%ld) %9.1f | %s | %.3f (%.3f)\n", lo, hi, minR, arg, gem, b1, mx/mn, hx/hn); }
}
int main(){ double t0=now();
  Om=calloc(LIM+1,1); isp=malloc(LIM+1); memset(isp,1,LIM+1); isp[0]=isp[1]=0;
  for(long i=2;i<=LIM;i++){ if(!isp[i]) continue; for(long j=2*i;j<=LIM;j+=i) isp[j]=0; for(long pk=i;pk<=LIM;pk*=i) for(long j=pk;j<=LIM;j+=pk) Om[j]++; }
  double complex *A=malloc(sizeof(double complex)*NFFT), *B=malloc(sizeof(double complex)*NFFT); if(!A||!B){ printf("geen geheugen\n"); return 1; }
  /* klassenfracties mod 3 en mod 5 van oneven priemen (g) en semipriemen (f) in [0, LIM] */
  double g3[3]={0},g5[5]={0},f3[3]={0},f5[5]={0}; long np=0, ns=0;
  memset(A,0,sizeof(double complex)*NFFT); memset(B,0,sizeof(double complex)*NFFT);
  for(long x=3;x<=LIM;x+=2){ if(is_opr(x)){ A[(x-1)/2]=1; np++; g3[x%3]++; g5[x%5]++; } if(is_semi(x)){ B[(x-1)/2]=1; ns++; f3[x%3]++; f5[x%5]++; } }
  for(int r=0;r<3;r++){ g3[r]/=np; f3[r]/=ns; } for(int r=0;r<5;r++){ g5[r]/=np; f5[r]/=ns; }
  printf("# Ronde 23 idee 9: Chen-komeet R_c(2n) = #{2n = priem + oneven semipriem} tot 10^7 (FFT 2^24), naast Goldbach R_G en tweede-orde R_2. %ld oneven priemen, %ld oneven semipriemen (p<q) <= %d.\n", np, ns, LIM);
  printf("# klassenfracties priemen mod 3: %.3f %.3f %.3f, mod 5: %.3f %.3f %.3f %.3f %.3f; semipriemen mod 3: %.3f %.3f %.3f, mod 5: %.3f %.3f %.3f %.3f %.3f\n", g3[0],g3[1],g3[2],g5[0],g5[1],g5[2],g5[3],g5[4],f3[0],f3[1],f3[2],f5[0],f5[1],f5[2],f5[3],f5[4]);
  double t1=now(); fft(A,NFFT,0); fft(B,NFFT,0); printf("# twee FFT's %.1f s\n", now()-t1);
  /* Chen: A*B -> in C? geen derde array: bewaar product in een nieuwe array door B te hergebruiken is onmogelijk zonder B te verliezen; dus: C = A*B in A? dan verliezen we A. Volgorde: eerst A^2 (Goldbach) in een kopie van A... geheugen: 3e array = 268 MB extra. */
  double complex *C=malloc(sizeof(double complex)*NFFT); if(!C){ printf("geen geheugen voor derde array\n"); return 1; }
  for(long i=0;i<NFFT;i++) C[i]=A[i]*B[i]; fft(C,NFFT,1);
  double fr3[32], fr5[32]; for(int r=0;r<3;r++){ fr3[r]=g3[r]; fr3[16+r]=f3[r]; } for(int r=0;r<5;r++){ fr5[r]=g5[r]; fr5[16+r]=f5[r]; }
  stats(C, "Chen-komeet R_c (priem + semipriem, geordend: elk paar één keer)", NULL, 0, fr3, fr5, 3, 5);
  for(long i=0;i<NFFT;i++) C[i]=A[i]*A[i]; fft(C,NFFT,1);
  for(int r=0;r<3;r++){ fr3[16+r]=g3[r]; } for(int r=0;r<5;r++){ fr5[16+r]=g5[r]; }
  stats(C, "Goldbach-komeet R_G (oneven priem + oneven priem, r <= r')", is_opr, 1, fr3, fr5, 3, 5);
  for(long i=0;i<NFFT;i++) C[i]=B[i]*B[i]; fft(C,NFFT,1);
  for(int r=0;r<3;r++){ fr3[r]=f3[r]; fr3[16+r]=f3[r]; } for(int r=0;r<5;r++){ fr5[r]=f5[r]; fr5[16+r]=f5[r]; }
  stats(C, "tweede-orde-komeet R_2 (semipriem + semipriem, m <= m')", is_semi, 1, fr3, fr5, 3, 5);
  /* verhouding R_c / (R_G R_2)^(1/2)-achtige schaal: gemiddelde R per komeet bij 2n ~ 10^6 en 10^7 en de heuristiek 2n * dens_p * dens_s met dens over [0,9n;1,1n] */
  long chk[]={500000,2500000,4900000};
  printf("\nheuristiek R_c ~ 2n * rho_p(n) * rho_s(n) (dichtheden per geheel getal bij n; som over alle r + m = 2n, r priem, m semipriem; beide oneven: factor 2 voor pariteit):\n");
  for(long i=0;i<NFFT;i++) C[i]=A[i]*B[i]; fft(C,NFFT,1);
  for(int c=0;c<3;c++){ long n=chk[c]; long lo=(long)(0.9*n), hi=(long)(1.1*n); long cp=0, cs=0; for(long x=lo|1;x<=hi;x+=2){ if(is_opr(x)) cp++; if(is_semi(x)) cs++; } double rp=(double)cp/(hi-lo), rs=(double)cs/(hi-lo);
    double sum=0; int cn=0; for(long n2=2*n-200;n2<=2*n+200;n2+=2){ sum+=creal(C[n2/2-1]); cn++; } printf("  2n = %ld: R_c = %.0f, 2 * 2n * rho_p * rho_s = %.0f, verh. %.3f\n", 2*n, sum/cn, 2*2.0*n*rp*rs, (sum/cn)/(2*2.0*n*rp*rs)); }
  printf("\ntijd %.1f s\n", now()-t0); return 0; }
