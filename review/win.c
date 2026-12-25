// structured enumeration for window [A,B]: n=6j (n>=1e9 assumed), n+1 prime or prime square, then smooth-part filters k=2..KF, then exact full check.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef uint32_t u32; typedef unsigned __int128 u128;
static u64 mulmod(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 pw(u64 a,u64 e,u64 m){u64 r=1;a%=m;while(e){if(e&1)r=mulmod(r,a,m);a=mulmod(a,a,m);e>>=1;}return r;}
static int isprime(u64 n){ if(n<2)return 0; static const u64 B[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%B[i]==0) return n==B[i]; }
  u64 d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
  for(int i=0;i<12;i++){u64 x=pw(B[i],d,n); if(x==1||x==n-1)continue; int ok=0; for(int r=1;r<s;r++){x=mulmod(x,x,n); if(x==n-1){ok=1;break;}} if(!ok)return 0;} return 1;}
static int issq_prime(u64 c){ u64 r=(u64)sqrtl((long double)c); while(r*r>c)r--; while((r+1)*(r+1)<=c)r++; return r*r==c && isprime(r);}
#define NSP 11
static const u32 SP[NSP]={2,3,5,7,11,13,17,19,23,29,31};
static u32 *pr; static int np;
static u64 exact_fail(u64 n){ // returns 0 if n passes all k (rigorous via K bound), else first failing k
  static u64 rem[200000]; static u32 tau[200000];
  u64 K=1; while(3.0*K < 3.53*cbrt((double)(n+K))*1.0000001) K++; K+=2;
  for(u64 k=1;k<=K;k++){rem[k]=n+k;tau[k]=1;}
  for(int pi=0;pi<np;pi++){ u64 p=pr[pi]; if(p*p>n+K)break; u64 r=(n+1)%p; u64 st=(r==0)?1:(p-r)+1;
    for(u64 k=st;k<=K;k+=p){ u64 x=rem[k]/p; int e=2; while(x%p==0){x/=p;e++;} rem[k]=x; tau[k]*=e; } }
  for(u64 k=1;k<=K;k++){ if(rem[k]>1)tau[k]*=2; if(tau[k]>3*k) return k; }
  return 0; }
int main(int argc,char**argv){
  u64 A=strtoull(argv[1],0,10),B=strtoull(argv[2],0,10); int KF=40;
  u64 sq=(u64)sqrt((double)B+100)+10; char*isc=calloc(sq+1,1); pr=malloc(4*(sq+1)); np=0;
  for(u64 i=2;i<=sq;i++){ if(!isc[i]){pr[np++]=i; for(u64 j=i*i;j<=sq;j+=i)isc[j]=1;} }
  u64 j0=(A+5)/6, j1=B/6; // n=6j in [A,B]
  const u64 SEG=1<<24; unsigned char*sv=malloc(SEG);
  u64 nprime=0,ncand=0,npass=0,nfin=0; u64 maxff=0, ffn=0; u64 stats[50]={0};
  for(u64 L=j0;L<=j1;L+=SEG){ u64 H=L+SEG-1; if(H>j1)H=j1; u64 len=H-L+1; memset(sv,1,len);
    for(int pi=2;pi<np;pi++){ u64 q=pr[pi]; if(q*q>6*H+1)break; // 6j+1 ≡0 mod q ; j ≡ -inv6
      static u64 invc; u64 inv6=pw(6%q,q-2,q); u64 jr=(q-inv6)%q; u64 st=(jr+q-(L%q))%q;
      for(u64 i=st;i<len;i+=q) sv[i]=0; }
    for(u64 i=0;i<len;i++){ u64 j=L+i; u64 n=6*j; if(n<A||n>B)continue; int cand=sv[i]; 
      if(!cand){ // prime square n+1=q^2 ?
        u64 m=n+1; u64 r=(u64)sqrtl((long double)m); while(r*r>m)r--; while((r+1)*(r+1)<=m)r++; if(r*r==m && r>=5 && isprime(r)) cand=1; }
      if(!cand||n+1<5) continue; ncand++;
      int ok=1;
      for(int k=2;k<=KF&&ok;k++){ u64 m=n+k; u32 ts=1; u64 c=m; for(int s=0;s<NSP;s++){u32 p=SP[s]; int e=1; while(c%p==0){c/=p;e++;} ts*=e;}
        u64 lim=3*(u64)k; if(c==1){ if(ts>lim)ok=0; continue;}
        if(2*ts>lim){ok=0;stats[k]++;continue;}
        if(3*ts>lim){ if(!isprime(c)){ok=0;stats[k]++;} continue;}
        if(4*ts>lim){ if(!(isprime(c)||issq_prime(c))){ok=0;stats[k]++;} continue;} }
      if(!ok)continue; npass++;
      u64 ff=exact_fail(n); if(ff==0){ printf("SURV %llu\n",(unsigned long long)n); nfin++; } else { if(ff>maxff){maxff=ff;ffn=n;} }
    }
  }
  printf("window [%llu,%llu] cand=%llu passfilter=%llu survivors=%llu maxff_among_filter_pass=%llu\n",(unsigned long long)A,(unsigned long long)B,(unsigned long long)ncand,(unsigned long long)npass,(unsigned long long)nfin,(unsigned long long)maxff);
}
