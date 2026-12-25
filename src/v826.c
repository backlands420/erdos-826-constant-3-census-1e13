// Independent check (different method): segmented divisor-count sieve. Tests tau(n+k) <= MUL*k (MUL = argv[4], default 2).
// For every n in [LO,HI] computes tau(n+k) exactly for k=1..K by full factorization in a sieve
// (no prime-pair shortcut), and counts n surviving inequalities tau(n+k)<=2k for k=1..j.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64;
int main(int argc,char**argv){
  u64 LO=strtoull(argv[1],0,10), HI=strtoull(argv[2],0,10); int K=atoi(argv[3]); int MUL=argc>4?atoi(argv[4]):2;
  u64 top=HI+K; u64 B=(u64)sqrtl((long double)top)+2;
  char*c=calloc(B+1,1); u64*P=malloc(8*(B/2+10)); int np=0;
  for(u64 i=2;i<=B;i++) if(!c[i]){P[np++]=i; for(u64 j=i*i;j<=B;j+=i)c[j]=1;}
  const u64 W=1<<21; u64 *rem=malloc(8*(W+K+1)); uint16_t *t=malloc(2*(W+K+1));
  u64 cnt[64]={0};
  for(u64 lo=LO;lo<=HI;lo+=W){ u64 hi=lo+W-1; if(hi>HI)hi=HI;
    u64 m0=lo+1, m1=hi+K; u64 L=m1-m0+1;
    for(u64 i=0;i<L;i++){rem[i]=m0+i; t[i]=1;}
    for(int j=0;j<np;j++){ u64 p=P[j]; if(p*p>m1)break; u64 s=(m0+p-1)/p*p;
      for(u64 m=s;m<=m1;m+=p){ u64 i=m-m0; u64 r=rem[i]/p; int e=1; while(r%p==0){r/=p;e++;} rem[i]=r; u64 nt=(u64)t[i]*(e+1); t[i]= nt>65535?65535:nt; } }
    for(u64 i=0;i<L;i++) if(rem[i]>1){ u64 nt=(u64)t[i]*2; t[i]=nt>65535?65535:nt; }
    for(u64 n=lo;n<=hi;n++){ for(int k=1;k<=K;k++){ if(t[n+k-m0]>MUL*k) break; cnt[k]++; if(k==K) printf("SURVK %llu\n",(unsigned long long)n);} }
  }
  printf("CNT"); for(int k=1;k<=K;k++) printf(" %llu",(unsigned long long)cnt[k]); printf("\n"); return 0; }
