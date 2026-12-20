/* Idee 6: hyperbool f-richting in C met QR-tabellen (mod 64, 63, 65, 11) als snelle verwerping. Meet stappen/s en de 30 s-grens. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
typedef unsigned long long u64; typedef __uint128_t u128;
static char q64[64], q63[63], q65[65], q11[11];
static u64 isqrt_u128(u128 x){ u64 r = (u64)sqrtl((long double)x); while((u128)r*r > x) r--; while((u128)(r+1)*(r+1) <= x) r++; return r; }
static int is_square(u128 x){ if(!q64[x&63]) return 0; u64 m63 = (u64)(x%63), m65=(u64)(x%65), m11=(u64)(x%11); if(!q63[m63]||!q65[m65]||!q11[m11]) return 0; u64 r=isqrt_u128(x); return (u128)r*r==x; }
int main(){
    for(int i=0;i<64;i++) q64[(i*i)&63]=1; for(int i=0;i<63;i++) q63[(i*i)%63]=1; for(int i=0;i<65;i++) q65[(i*i)%65]=1; for(int i=0;i<11;i++) q11[(i*i)%11]=1;
    struct { const char* naam; u64 p, q; } R[] = {
        {"A (p,q~10^7.5, b~10^5)", 31522823ULL, 31722811ULL},   /* priemen in de buurt (gecontroleerd in Python) */
        {"D (p~10^7, q~10^8)", 10000019ULL, 100000007ULL},
        {"B (p~10^6, q~10^9)", 1000003ULL, 1000000007ULL},
        {"C (p~10^3, q~10^12)", 1009ULL, 1000000000039ULL}};
    double rate = 0;
    for(int i=0;i<4;i++){
        u128 m = (u128)R[i].p*R[i].q; u64 f = isqrt_u128(m); if((u128)f*f<m) f++;
        u64 f_echt = (R[i].p+R[i].q)/2; u64 verwacht = f_echt - f + 1;
        clock_t t0 = clock(); u64 steps=0; u64 limiet = 2000000000ULL; u64 ff=f; int gevonden=0;
        while(steps < limiet){ steps++; if(is_square((u128)ff*ff - m)){ gevonden=1; break;} ff++; }
        double t = (double)(clock()-t0)/CLOCKS_PER_SEC; if(steps>1000000) rate = steps/t;
        printf("  %-24s stappen nodig %llu: %s in %.2fs (%.0f stappen/s)%s\n", R[i].naam, verwacht, gevonden? "gevonden":"NIET binnen limiet", t, steps/t, gevonden && ff!=f_echt ? " FOUT":"");
        if(!gevonden) printf("      voorspelde tijd %.0f s\n", verwacht/rate);
    }
    double dmax = 30*rate;
    printf("reikwijdte in 30 s bij %.2e stappen/s: d_max = %.2e stappen. Oplosbaar ⇔ f − √m ≤ d_max ⇔ √m(√r−1)²/√r ≤ 2 d_max, r = q/p:\n", rate, dmax);
    for(int e=10;e<=40;e+=5){ double sm=pow(10,e/2.0), c=2*dmax/sm; double s=((2+c)+sqrt((2+c)*(2+c)-4))/2; double r=s*s;
        printf("  m=10^%d (n=10^%d): r_max = q/p ≤ %.6g  (b_max = %.3e = %.1e·√m)\n", e, 2*e, r, sm*(s-1/s)/2, (s-1/s)/2); }
    printf("  ter vergelijking: proefdeling in 30 s haalt p ≤ %.1e (ongeacht m); de hyperbool is onbegrensd in m zolang q/p ≤ r_max(m).\n", dmax);
    return 0;
}
