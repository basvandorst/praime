/* Ronde 26, idee 10: het 4 %-overschot van de Chen-komeet (23.9) en de 2–3 % van de tweede-orde-komeet (22.9).
   Voor steekproef-2n in drie banden: gemeten R_c(2n) = #{r + m = 2n: r oneven priem, m oneven semipriem p<q} en R_2(2n) = #{m ≤ m': m + m' = 2n beide semipriem};
   verwachting (a) constant: 2·2n·ρ_p(n)·ρ_s(n) (lokale dichtheden per geheel getal bij n, 23.9), (b) convolutie van lokale dichtheden per oneven getal
   Σ_{oneven r} ρ_p(r) ρ_s(2n−r) (blokken van 2^16), (c) convolutie × restklasseproduct ∏_{ℓ≤97} h_ℓ(2n mod ℓ) met h_ℓ(c) = ℓ Σ_{a+b≡c} g_a f_b,
   g = klassenfracties priemen (0 / 1/(ℓ−1)), f = gewogen klassenfracties semipriemen (f₀(ℓ) = gewicht van ℓ | m in de convolutie), plus staartfactor ∏_{ℓ>97}(1 − 1/(ℓ−1)²).
   gcc -O2 -o code/r26_10_chenrest code/r26_10_chenrest.c -lm ; ./code/r26_10_chenrest > results/r26_10_raw.txt */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define LIM 10000000
#define BLK 65536
static unsigned char *Om, *isp;
static int semi(long m){ if(m<9 || (m&1)==0 || Om[m]!=2) return 0; long r=(long)sqrt((double)m); while(r*r>m) r--; while((r+1)*(r+1)<=m) r++; return r*r!=m; }
static int prim(long m){ return m>=3 && (m&1) && isp[m]; }
static double *rp, *rs;  /* dichtheid per oneven getal per blok */
static int LS[25]={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101};
int main(){
  clock_t t0=clock();
  Om=calloc(LIM+1,1); isp=malloc(LIM+1); memset(isp,1,LIM+1); isp[0]=isp[1]=0;
  for(long i=2;i<=LIM;i++){ if(!isp[i]) continue; for(long j=2*i;j<=LIM;j+=i) isp[j]=0; for(long pk=i;pk<=LIM;pk*=i) for(long j=pk;j<=LIM;j+=pk) Om[j]++; }
  int nb=LIM/BLK+1; rp=calloc(nb,8); rs=calloc(nb,8);
  for(int b=0;b<nb;b++){ long lo=(long)b*BLK, hi=lo+BLK; if(hi>LIM+1) hi=LIM+1; long cp=0,cs=0,no=0; for(long x=lo|1;x<hi;x+=2){ no++; if(prim(x)) cp++; if(semi(x)) cs++; } rp[b]=no? (double)cp/no:0; rs[b]=no? (double)cs/no:0; }
  /* staartfactor ℓ > 101 tot 10^6: ∏ (1 − 1/(ℓ−1)^2) (f₀ ≈ 0 daar) */
  double tailG=1.0; { char *sv=calloc(1000001,1); for(long i=2;i<=1000000;i++){ if(sv[i]) continue; if(i>101) tailG*=1-1.0/((i-1.0)*(i-1.0)); for(long j=i*i;j<=1000000;j+=i) sv[j]=1; } free(sv); }
  printf("# staartfactor prod_{101<l<=1e6}(1-1/(l-1)^2) = %.5f ; zeef %.1f s\n", tailG, (double)(clock()-t0)/CLOCKS_PER_SEC);
  printf("# kolommen: n2 Rc Ec_const Ec_conv Ec_full resfac_c | R2 E2_const E2_conv E2_full resfac_2\n");
  long centers[3]={1000000,3000000,9800000}; int NS=40;
  for(int ci=0;ci<3;ci++){ long c=centers[ci];
    for(int s=0;s<NS;s++){ long n2 = c + 2*(s - NS/2)*7;   /* even, stap 14: alle klassen mod 3,5,7 */
      long n=n2/2;
      /* gemeten */
      long Rc=0; for(long r=3;r<n2;r+=2) if(isp[r] && semi(n2-r)) Rc++;
      long R2=0; for(long m=9;m<=n;m+=2) if(semi(m) && semi(n2-m)) R2++;
      /* (a) constant */
      double rpn=rp[n/BLK], rsn=rs[n/BLK];
      double Ec_const=2.0*n2*(rpn/2)*(rsn/2);   /* per geheel getal = helft van per oneven */
      double E2_const=0.5*2.0*n2*(rsn/2)*(rsn/2);
      /* (b) convolutie per oneven r */
      double Ec_conv=0, E2_conv=0; double w0[25]={0}, wtot=0, v0[25]={0}, vtot=0;
      for(long r=3;r<n2;r+=2){ long m=n2-r; double a=rp[r/BLK]*rs[m/BLK]; Ec_conv+=a; double b=rs[r/BLK]*rs[m/BLK]; E2_conv+=b; }
      E2_conv*=0.5;
      /* gewogen klasse-0-fracties van de semipriemen in de convolutie: f0_c(l) = Σ_{m semi, l|m} ρ_p(2n−m) / Σ_{m semi} ρ_p(2n−m); voor R2 gewicht ρ_s(2n−m) */
      for(long m=9;m<n2;m+=2){ if(!semi(m)) continue; double wp=rp[(n2-m)/BLK], ws=rs[(n2-m)/BLK]; wtot+=wp; vtot+=ws; for(int k=0;k<25;k++) if(m%LS[k]==0){ w0[k]+=wp; v0[k]+=ws; } }
      double resc=tailG, res2=tailG;
      for(int k=0;k<25;k++){ int l=LS[k]; double f0=w0[k]/wtot, f0b=v0[k]/vtot; int cc=n2%l;
        /* g: priem 0 in klasse 0, 1/(l-1) elders; f: f0 in 0, (1-f0)/(l-1) elders */
        double hc=0, h2=0;
        for(int a=0;a<l;a++){ int b=((cc-a)%l+l)%l; double ga=(a==0)?0:1.0/(l-1); double fb=(b==0)?f0:(1-f0)/(l-1); hc+=ga*fb; double fa2=(a==0)?f0b:(1-f0b)/(l-1); double fb2=(b==0)?f0b:(1-f0b)/(l-1); h2+=fa2*fb2; }
        resc*=l*hc; res2*=l*h2; }
      printf("%ld %ld %.1f %.1f %.1f %.4f | %ld %.1f %.1f %.1f %.4f\n", n2, Rc, Ec_const, Ec_conv, Ec_conv*resc, resc, R2, E2_const, E2_conv, E2_conv*res2, res2);
    }
  }
  printf("# tijd %.1f s\n", (double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
