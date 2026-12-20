// E4/E5: class numbers h(d) for all negative fundamental d, |d|<=D; L(1,chi_d); least split prime n+(d)
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static int sqfree(long m){ for(long p=2;p*p<=m;p++){ if(m%(p*p)==0) return 0; } return 1; }
int main(int argc,char**argv){
  long D=atol(argv[1]);
  int*h=calloc(D+1,sizeof(int));
  long A=(long)sqrt(D/3.0)+1;
  for(long a=1;a<=A;a++) for(long b=-a+1;b<=a;b++){
    long c0=a; // c>=a; if c==a need b>=0
    long b2=b*b;
    for(long c=c0; 4*a*c-b2<=D; c++){
      if(c==a && b<0) continue;
      long dd=4*a*c-b2; if(dd>0) h[dd]++;
    }
  }
  // small primes + QR tables
  int NP=20000; char*isc=calloc(NP,1); int pr[3000]; int np=0;
  for(int i=2;i<NP;i++) if(!isc[i]){ if(np<3000) pr[np++]=i; for(int j=2*i;j<NP;j+=i) isc[j]=1; }
  FILE*o=fopen("classno.tsv","w");
  // squarefree sieve for |d| and |d|/4
  char*sf=malloc(D+1); for(long i=0;i<=D;i++) sf[i]=1;
  for(long p=2;p*p<=D;p++) for(long j=p*p;j<=D;j+=p*p) sf[j]=0;
  for(long dd=3; dd<=D; dd++){
    int fund=0;
    if(dd%4==3 && sf[dd]) fund=1;
    else if(dd%4==0){ long m=dd/4; if((m%4==1||m%4==2) && sf[m]) fund=1; }
    if(!fund) continue;
    long d=-dd; double w=(dd==3)?6:(dd==4)?4:2;
    double L=2*M_PI*h[dd]/(w*sqrt((double)dd));
    // least split prime: chi_d(p)=+1
    int nplus=-1;
    for(int k=0;k<np;k++){ int p=pr[k]; int chi;
      if(p==2){ if(dd%2==0) chi=0; else { long r=((d%8)+8)%8; chi=(r==1)?1:-1; } }
      else { long r=((d%p)+p)%p; if(r==0) chi=0; else { long e=(p-1)/2, b=r, res=1; while(e){ if(e&1) res=res*b%p; b=b*b%p; e>>=1;} chi=(res==1)?1:-1; } }
      if(chi==1){ nplus=p; break; } }
    fprintf(o,"%ld\t%d\t%.6f\t%d\n",d,h[dd],L,nplus);
  }
  fclose(o);
}
