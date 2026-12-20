/* Ronde 25, idee 10: banden van drie kometen uit FFT-convolutie (2^24): R2 = semi+semi, Rc = priem+semi, RG = priem+priem, 2n <= 1e7.
   Uitvoer: klassenfracties van semipriemen en priemen mod L (L = 3,4,5,7,8) in twee x-banden, en gemiddelde R per klasse 2n mod L in de bijbehorende
   2n-banden [2e5,4e5] en [5e6,1e7]. gcc -O2 -o code/r25_10_kometen code/r25_10_kometen.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#define LIM 10000000
#define NFFT (1<<24)
static void fft(double complex *a, int n, int inv){
  for(int i=1,j=0;i<n;i++){ int bit=n>>1; for(;j&bit;bit>>=1) j^=bit; j^=bit; if(i<j){ double complex t=a[i]; a[i]=a[j]; a[j]=t; } }
  for(int len=2;len<=n;len<<=1){ double ang=2*M_PI/len*(inv?-1:1); double complex wl=cos(ang)+I*sin(ang);
    for(int i=0;i<n;i+=len){ double complex w=1; for(int j=0;j<len/2;j++){ double complex u=a[i+j], v=a[i+j+len/2]*w; a[i+j]=u+v; a[i+j+len/2]=u-v; w*=wl; } } }
  if(inv) for(int i=0;i<n;i++) a[i]/=n;
}
static unsigned char *Om, *isp;
static int semi(long m){ if(m<9 || (m&1)==0 || Om[m]!=2) return 0; long r=(long)sqrt((double)m); while(r*r>m) r--; while((r+1)*(r+1)<=m) r++; return r*r!=m; }
static int prim(long m){ return m>=3 && (m&1) && isp[m]; }
int main(){
  Om = calloc(LIM+1,1); isp = malloc(LIM+1); memset(isp,1,LIM+1); isp[0]=isp[1]=0;
  for(long i=2;i<=LIM;i++){ if(!isp[i]) continue; for(long j=2*i;j<=LIM;j+=i) isp[j]=0; for(long pk=i; pk<=LIM; pk*=i) for(long j=pk;j<=LIM;j+=pk) Om[j]++; }
  int Ls[5]={3,4,5,7,8};
  long bandx[2][2]={{200000,400000},{5000000,10000000}};
  /* klassenfracties van semipriemen en priemen <= x_hi per band */
  for(int b=0;b<2;b++){ long xh=bandx[b][1];
    for(int li=0;li<5;li++){ int L=Ls[li]; long cs[8]={0},cp[8]={0}; long ns=0,npr=0;
      for(long m=3;m<=xh;m+=2){ if(semi(m)){ cs[m%L]++; ns++; } if(prim(m)){ cp[m%L]++; npr++; } }
      printf("FRAC band=%d L=%d semi", b, L); for(int r=0;r<L;r++) printf(" %.5f", (double)cs[r]/ns); printf(" | priem"); for(int r=0;r<L;r++) printf(" %.5f", (double)cp[r]/npr); printf(" | ns=%ld np=%ld\n", ns, npr);
    }
  }
  double complex *A = malloc(sizeof(double complex)*NFFT), *B = malloc(sizeof(double complex)*NFFT);
  if(!A||!B){ printf("geen geheugen\n"); return 1; }
  memset(A,0,sizeof(double complex)*NFFT); memset(B,0,sizeof(double complex)*NFFT);
  for(long m=3;m<=LIM;m+=2){ if(semi(m)) A[(m-1)/2]=1; if(prim(m)) B[(m-1)/2]=1; }
  fft(A,NFFT,0); fft(B,NFFT,0);
  /* drie producten: we hebben maar twee arrays; doe Rc = A*B eerst in B? dan zijn A (FFT semi) en B (FFT priem) nodig voor RG.
     Volgorde: C = A*B -> inverse in B (B verloren) ... we hebben FFT(priem) dan niet meer voor RG. Los op: RG apart via tweede pass. */
  for(int pass=0; pass<3; pass++){
    /* pass 0: R2 = A*A ; pass 1: Rc = A*B ; pass 2: RG = B*B.  Herbereken FFT's waar nodig. */
    double complex *T = malloc(sizeof(double complex)*NFFT); if(!T){ printf("geen geheugen T\n"); return 1; }
    if(pass==0) for(long i=0;i<NFFT;i++) T[i]=A[i]*A[i];
    if(pass==1) for(long i=0;i<NFFT;i++) T[i]=A[i]*B[i];
    if(pass==2) for(long i=0;i<NFFT;i++) T[i]=B[i]*B[i];
    fft(T,NFFT,1);
    const char *nm[3]={"R2 semi+semi","Rc priem+semi","RG priem+priem"};
    for(int b=0;b<2;b++){ long lo=bandx[b][0], hi=bandx[b][1];
      for(int li=0;li<5;li++){ int L=Ls[li]; double s[8]={0}; long c[8]={0};
        for(long n2=lo; n2<=hi; n2+=2){ long k=n2/2-1; double R=creal(T[k]); s[n2%L]+=R; c[n2%L]++; }
        double tot=0; int nc=0; for(int r=0;r<L;r++) if(c[r]){ tot+=s[r]/c[r]; nc++; } double gem=tot/nc;
        printf("BAND pass=%d %s band=%d L=%d", pass, nm[pass], b, L); for(int r=0;r<L;r++) printf(" %s", c[r]? ({ static char bf[32]; snprintf(bf,32,"%.4f", s[r]/c[r]/gem); bf; }) : "-"); printf("\n");
      }
    }
    free(T);
  }
  return 0;
}
