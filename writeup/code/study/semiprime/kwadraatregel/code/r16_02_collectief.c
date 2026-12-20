// Ronde 16, idee 2: collectieve zeef voor f(m) = (p+q)/2 over alle semipriemen m = pq <= N.
// gebruik: r16_02_collectief N [m1 m2 ...]  -> drukt tijden, telling, checksum, f(mi) en steekproef per-instantie-kosten.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static uint64_t isq(uint64_t x){uint64_t r=(uint64_t)sqrtl((long double)x);while(r*r>x)r--;while((r+1)*(r+1)<=x)r++;return r;}
static uint64_t rng=88172645463325252ULL; static uint64_t xr(){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
int main(int argc,char**argv){
  uint32_t N=(uint32_t)strtoul(argv[1],0,10);
  double t0=now();
  uint32_t *spf=calloc((size_t)N+1,4);           // kleinste priemfactor
  for(uint32_t i=2;i<=N;i++) if(!spf[i]){ spf[i]=i; if((uint64_t)i*i<=N) for(uint32_t j=i*i;j<=N;j+=i) if(!spf[j]) spf[j]=i; }
  double t1=now();
  // f voor alle semipriemen: m oneven, p=spf[m]<q=m/p, q priem (spf[q]==q)
  uint64_t cnt=0, chk=0, fsum=0;
  for(uint32_t m=15;m<=N;m+=2){ uint32_t p=spf[m]; if(p==m) continue; uint32_t q=m/p; if(q<=p||spf[q]!=q) continue; uint32_t f=(p+q)/2; cnt++; chk=chk*1000003ULL+f; fsum+=f; }
  double t2=now();
  printf("N=%u zeef %.3f s, f-lus %.3f s, totaal %.3f s, semipriemen %llu, ns/semipriem %.1f, ns/semipriem alleen f-lus %.1f, checksum %llu\n",
     N,t1-t0,t2-t1,t2-t0,(unsigned long long)cnt,(t2-t0)*1e9/cnt,(t2-t1)*1e9/cnt,(unsigned long long)chk);
  for(int i=2;i<argc;i++){ uint32_t m=(uint32_t)strtoul(argv[i],0,10); uint32_t p=spf[m],q=m/p; printf("f(%u)=%u\n",m,(p+q)/2); }
  // ijking: hyperboolstap (isqrt-controle) en proefdelingsstap (modulo)
  volatile uint64_t sink=0; uint64_t R=20000000ULL; double a=now();
  for(uint64_t k=0;k<R;k++){ uint64_t x=3000017ULL+k; uint64_t y=x*x-2999999ULL; uint64_t r=isq(y); sink+= (r*r==y); }
  double hs=(now()-a)/R; a=now();
  uint64_t m0=N-1; for(uint64_t k=3;k<R;k+=2){ sink+=(m0%k==0); }
  double ts=(now()-a)/(R/2);
  printf("ijking: hyperboolstap %.1f ns, proefdelingsstap %.1f ns\n",hs*1e9,ts*1e9);
  // steekproef: 20000 willekeurige semipriemen in [N/2,N]: gemiddelde stappen hyperbool (d+1) en proefdeling ((p-1)/2 oneven kandidaten), beste van beide
  uint64_t S=0; double sh=0,st=0,sb=0; long double sh2=0;
  while(S<20000){ uint32_t m=(uint32_t)(N/2+ xr()%(N/2)); if(!(m&1)) continue; uint32_t p=spf[m]; if(p==m) continue; uint32_t q=m/p; if(q<=p||spf[q]!=q) continue;
     uint32_t f=(p+q)/2; uint32_t c=isq(m); if(c*c<m) c++; double dh=(double)(f-c+1), dt=(double)((p-1)/2);
     double th=dh*hs, tt=dt*ts; sh+=th; st+=tt; sb+= (th<tt?th:tt); S++; }
  printf("steekproef %llu semipriemen in [N/2,N]: E[T_hyperbool] %.3g s, E[T_proefdeling] %.3g s, E[min] %.3g s\n",(unsigned long long)S,sh/S,st/S,sb/S);
  printf("Q* (bulk wint vanaf) hyperbool %.1f, proefdeling %.1f, beste-van-beide %.1f vragen\n",(t2-t0)/(sh/S),(t2-t0)/(st/S),(t2-t0)/(sb/S));
  return (int)(sink&0);
}
