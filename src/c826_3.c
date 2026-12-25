// Census of n <= X with tau(n+k) <= 3k for all k>=1  (Erdos #826, constant 3).
// Stage 1 (n>=100): n+1 prime and n+2 in {2q,4q,2q^2}; or n+1=p^2 (separate list). Small n brute.
// Stage 2: for survivors, compute tau(n+k) by factorization for k=3..KMAX, reject on first failure.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 mulmod(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 powmod(u64 a,u64 e,u64 m){u64 r=1;a%=m;while(e){if(e&1)r=mulmod(r,a,m);a=mulmod(a,a,m);e>>=1;}return r;}
static int isprime(u64 n){ if(n<2)return 0; static const u64 sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
 for(int i=0;i<12;i++){if(n%sp[i]==0)return n==sp[i];}
 u64 d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
 for(int i=0;i<12;i++){u64 a=sp[i];u64 x=powmod(a,d,n);if(x==1||x==n-1)continue;int ok=0;for(int r=1;r<s;r++){x=mulmod(x,x,n);if(x==n-1){ok=1;break;}}if(!ok)return 0;}
 return 1;}
static u64 gcdu(u64 a,u64 b){while(b){u64 t=a%b;a=b;b=t;}return a;}
static u64 rho(u64 n){ if(n%2==0)return 2; for(u64 c=1;;c++){u64 x=2,y=2,d=1,q=1,ys=2; u64 m=128,r=1;
  do{ x=y; for(u64 i=0;i<r;i++) y=(mulmod(y,y,n)+c)%n; u64 k=0; do{ ys=y; for(u64 i=0;i<m&&i<r-k;i++){ y=(mulmod(y,y,n)+c)%n; q=mulmod(q,x>y?x-y:y-x,n);} d=gcdu(q,n); k+=m;}while(k<r&&d==1); r<<=1;}while(d==1);
  if(d==n){ do{ ys=(mulmod(ys,ys,n)+c)%n; d=gcdu(x>ys?x-ys:ys-x,n);}while(d==1);} if(d!=n)return d;}}
static int *SP; static int NSP;
// tau of n (n < 2^63), via trial division by small primes then rho
static u64 tau_rest(u64 n){ if(n==1)return 1; if(isprime(n))return 2; u64 d=rho(n); // combine factorizations
  // collect prime factors of d and n/d recursively, counting multiplicity properly:
  u64 st[64];int ns=0; u64 pf[64];int np=0; st[ns++]=n;
  while(ns){u64 m=st[--ns]; if(m==1)continue; if(isprime(m)){pf[np++]=m;continue;} u64 f=rho(m); st[ns++]=f; st[ns++]=m/f;}
  // sort
  for(int i=1;i<np;i++){u64 v=pf[i];int j=i-1;while(j>=0&&pf[j]>v){pf[j+1]=pf[j];j--;}pf[j+1]=v;}
  u64 t=1;int i=0;while(i<np){int j=i;while(j<np&&pf[j]==pf[i])j++;t*=(j-i+1);i=j;} return t;}
static u64 tau(u64 n){ u64 t=1; for(int i=0;i<NSP;i++){ u64 p=SP[i]; if(p*p>n)break; if(n%p==0){int e=0;do{n/=p;e++;}while(n%p==0);t*=e+1;} }
  if(n>1){ if((u64)SP[NSP-1]*SP[NSP-1]>=n) t*=2; else t*=tau_rest(n);} return t;}
int main(int argc,char**argv){
  u64 LO=strtoull(argv[1],0,10), HI=strtoull(argv[2],0,10); int KMAX=atoi(argv[3]); int KT=atoi(argv[4]);
  // small primes up to 1000 for trial division
  int lim=1000; NSP=0; SP=malloc(sizeof(int)*200); for(int a=2;a<=lim;a++){int pr=1;for(int b=2;b*b<=a;b++)if(a%b==0){pr=0;break;} if(pr)SP[NSP++]=a;}
  // base primes up to sqrt(HI+2)
  u64 B=(u64)sqrtl((long double)HI+2)+2; char*bs=calloc(B+1,1); int*bp=malloc(sizeof(int)*(B/2+10)); int nb=0;
  for(u64 i=2;i<=B;i++){ if(!bs[i]){ bp[nb++]=i; for(u64 j=i*i;j<=B;j+=i) bs[j]=1; } }
  u64 cnt[64]={0}; // survivors after k
  const u64 SEG=1<<22; // n-range per segment (even n only matter)
  char *sa=malloc(SEG+4), *sb=malloc(SEG/2+4), *sc=malloc(SEG/4+4);
  u64 nsurv2=0;
  for(u64 lo=LO; lo<=HI; lo+=SEG){ u64 hi=lo+SEG-1; if(hi>HI)hi=HI;
    // sa[i]: is (lo+i+1) prime, i in [0,hi-lo]
    u64 a0=lo+1, a1=hi+1; memset(sa,1,hi-lo+1);
    for(int j=0;j<nb;j++){u64 p=bp[j]; if(p*p>a1)break; u64 s=(a0+p-1)/p*p; if(s<p*p)s=p*p; for(u64 m=s;m<=a1;m+=p) sa[m-a0]=0;}
    if(a0<=1) sa[1-a0]=0; if(a0==0) sa[0]=0;
    // sb[j]: is (b0+j) prime, b0=(lo+2)/2 ... for even n: q=(n+2)/2
    u64 b0=(lo+2)/2, b1=(hi+2)/2; memset(sb,1,b1-b0+1);
    for(int j=0;j<nb;j++){u64 p=bp[j]; if(p*p>b1)break; u64 s=(b0+p-1)/p*p; if(s<p*p)s=p*p; for(u64 m=s;m<=b1;m+=p) sb[m-b0]=0;}
    if(b0<=1) sb[1-b0]=0;
    u64 c0=(lo+2)/4, c1=(hi+2)/4; memset(sc,1,c1-c0+1);
    for(int j=0;j<nb;j++){u64 p=bp[j]; if(p*p>c1)break; u64 s=(c0+p-1)/p*p; if(s<p*p)s=p*p; for(u64 m=s;m<=c1;m+=p) sc[m-c0]=0;}
    if(c0<=1) sc[1-c0]=0; if(c0==0) sc[0]=0;
    for(u64 n=lo;n<=hi;n++){
      if(n<100){ // brute for small n
        int ok=1; int k; for(k=1;k<=KMAX;k++){ if(tau(n+k)>3*(u64)k){ok=0;break;} cnt[k]++; } if(ok){ for(k=KMAX+1;k<=KT;k++){ if(tau(n+k)>3*(u64)k){ok=0;break;} } if(ok) printf("SURV %llu\n",(unsigned long long)n); else printf("LATEFAIL %llu %d\n",(unsigned long long)n,k);} continue; }
      if(n&1) continue; if(!sa[n-lo]) continue;
      { int ok2=0; if(sb[(n+2)/2-b0]) ok2=1; else if(((n+2)&3)==0 && sc[(n+2)/4-c0]) ok2=1; if(!ok2) continue; }
      cnt[1]++; cnt[2]++; nsurv2++;
      int k; int ok=1; for(k=3;k<=KMAX;k++){ if(tau(n+k)>3*(u64)k){ok=0;break;} cnt[k]++; }
      if(ok){ for(k=KMAX+1;k<=KT;k++){ if(tau(n+k)>3*(u64)k){ok=0;break;} } if(ok) printf("SURV %llu\n",(unsigned long long)n); else printf("LATEFAIL %llu %d\n",(unsigned long long)n,k); }
    }
  }
  // special families (n>=100): n+1=p^2 ; n+1 prime and n+2=2q^2
  u64 ex[2]={0,0};
  for(u64 p=2; (p*p-1)<=HI; p++){ if(!isprime(p)) continue; u64 n=p*p-1; if(n<100||n<LO) continue; int ok=1,k; for(k=1;k<=KMAX;k++){ if(tau(n+k)>3*(u64)k){ok=0;break;} cnt[k]++; } ex[0]++; if(ok){ for(k=KMAX+1;k<=KT;k++){ if(tau(n+k)>3*(u64)k){ok=0;break;} } if(ok) printf("SURV %llu (p^2-1)\n",(unsigned long long)n); else printf("LATEFAIL %llu %d\n",(unsigned long long)n,k);} }
  for(u64 q=3; 2*q*q-2<=HI; q+=2){ if(!isprime(q)) continue; u64 n=2*q*q-2; if(n<100||n<LO) continue; if(!isprime(n+1)) continue; int ok=1,k; for(k=1;k<=KMAX;k++){ if(tau(n+k)>3*(u64)k){ok=0;break;} cnt[k]++; } ex[1]++; if(ok){ for(k=KMAX+1;k<=KT;k++){ if(tau(n+k)>3*(u64)k){ok=0;break;} } if(ok) printf("SURV %llu (2q^2-2)\n",(unsigned long long)n); else printf("LATEFAIL %llu %d\n",(unsigned long long)n,k);} }
  printf("EXTRA %llu %llu\n",(unsigned long long)ex[0],(unsigned long long)ex[1]);
  fprintf(stderr,"range %llu..%llu\n",(unsigned long long)LO,(unsigned long long)HI);
  printf("CNT"); for(int k=1;k<=KMAX;k++) printf(" %llu",(unsigned long long)cnt[k]); printf("\n");
  return 0; }
