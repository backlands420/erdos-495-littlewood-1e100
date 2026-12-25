// Direct exact scan 1<=n<=NMAX. Exact integer A_2, A_3 (nearest-integer m),
// tests 10000*A2*A3 < C*n for C in {100000 (c=10), 10000 (c=1), 182 (c=0.0182)},
// and tracks strict prefix records of L(n)=n*||n sqrt2||*||n sqrt3||, where
// ||n sqrt d|| = A_d / (n sqrt d + m_d) computed in long double from exact integers.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned __int128 u128;
typedef unsigned long long u64;

static u64 isqrt128(u128 x){ u64 r=(u64)sqrtl((long double)x); while((u128)r*r>x) r--; while((u128)(r+1)*(r+1)<=x) r++; return r; }

int main(int argc,char**argv){
  u64 NMAX=strtoull(argv[1],0,10), VMAX=strtoull(argv[2],0,10); // VMAX: limit for c=10,c=1 lists
  FILE*f10=fopen("brute_c10.txt","w"),*f1=fopen("brute_c1.txt","w"),*fs=fopen("brute_c0182.txt","w"),*fr=fopen("brute_records.txt","w");
  u64 f2=1,f3=1; // floor(1*sqrt2)=1, floor(sqrt3)=1
  long double best=1e30L; long double s2=sqrtl(2.0L), s3=sqrtl(3.0L); long double minratio=1e30L;
  for(u64 n=1;n<=NMAX;n++){
    u128 N2=(u128)n*n, t2=2*N2, t3=3*N2;
    while((u128)(f2+1)*(f2+1)<=t2) f2++;
    while((u128)(f3+1)*(f3+1)<=t3) f3++;
    u64 m2 = (t2 <= (u128)f2*f2+f2) ? f2 : f2+1;   // n sqrt2 < f+1/2  <=> 2n^2 <= f^2+f
    u64 m3 = (t3 <= (u128)f3*f3+f3) ? f3 : f3+1;
    u128 mm2=(u128)m2*m2, mm3=(u128)m3*m3;
    u64 A2=(u64)(t2>mm2? t2-mm2 : mm2-t2), A3=(u64)(t3>mm3? t3-mm3: mm3-t3);
    u128 P=(u128)A2*A3*10000;
    if(n<=VMAX){ if(P<(u128)100000*n) fprintf(f10,"%llu\n",n); if(P<(u128)10000*n) fprintf(f1,"%llu\n",n); }
    if(P<(u128)182*n) fprintf(fs,"%llu %llu %llu\n",n,A2,A3);
    long double L=(long double)n*A2*A3/(((long double)n*s2+m2)*((long double)n*s3+m3));
    if(L<best){ if(best<1e29L){ long double r=L/best; if(1-r<minratio) minratio=1-r;} best=L; fprintf(fr,"%llu %.15Le %llu %llu\n",n,L,A2,A3); }
    else { long double r=(L-best)/best; if(r<minratio) minratio=r; }
  }
  printf("final min L up to %llu = %.15Le ; min relative gap to running min = %.3Le\n",NMAX,best,minratio);
  fclose(f10);fclose(f1);fclose(fs);fclose(fr); return 0;
}
