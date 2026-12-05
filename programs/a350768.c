/* OEIS A350768: a(1) = 1; if a(n) has occurred exactly k times in a(1..n), then
 * a(n+1) = k * q_k(n), where q_k(n) = number of distinct values occurring exactly k times in a(1..n).
 * Usage: a350768 N [bfile]
 *   - optional check against an OEIS b-file ("index value" lines);
 *   - at checkpoints: K = max count, mex = least positive integer not yet seen,
 *     Q1 = max of q_1 over the times at which a new value appeared,
 *     and a check of the prime bound  mex <= least prime > max(K, Q1);
 *   - q_1, q_2, q_4, q_8, q_16 at the checkpoint;
 *   - final counts of the values 1..6.  Memory: 12 bytes per term. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64; typedef uint32_t u32;
static int isprime(u64 p){ if(p<2) return 0; for(u64 d=2; d*d<=p; d++) if(p%d==0) return 0; return 1; }
int main(int argc,char**argv){
  u64 N=strtoull(argv[1],0,10);
  u32 *occ=calloc(N+2,4), *q=calloc(N+2,4), *seq=0;
  if(argc>2) seq=malloc((N+2)*4);
  u64 x=1,K=1,Q1=0,mex=1,ck=10,bad=0; occ[1]=1; q[1]=1; if(seq) seq[1]=1;
  /* time 1: the value 1 is new and q_1 = 1 after its entry */
  Q1=1;
  for(u64 n=1;n<N;n++){
    u64 k=occ[x], y=k*q[k];          /* a(n+1) */
    if(y>N+1){ fprintf(stderr,"value too large\n"); return 1; }
    u32 c=occ[y]; if(c) q[c]--; occ[y]=c+1; q[c+1]++; if(c+1>K) K=c+1;
    if(c==0 && q[1]>Q1) Q1=q[1];     /* new value entered level 1: q_1 after the entry */
    x=y; if(seq) seq[n+1]=(u32)y;
    while(occ[mex]) mex++;
    if(n+1==ck||n+1==2*ck||n+1==5*ck){
      u64 m=(K>Q1?K:Q1)+1; while(!isprime(m)) m++;
      int ok = mex<=m; if(!ok) bad++;
      printf("n=%llu K=%llu mex=%llu Q1=%llu mex-K=%lld bound=%llu %s q1,2,4,8,16=%u %u %u %u %u occ(1..6)=%u %u %u %u %u %u\n",
        (unsigned long long)(n+1),(unsigned long long)K,(unsigned long long)mex,(unsigned long long)Q1,
        (long long)mex-(long long)K,(unsigned long long)m, ok?"ok":"VIOLATED",q[1],q[2],q[4],q[8],q[16],occ[1],occ[2],occ[3],occ[4],occ[5],occ[6]);
      fflush(stdout); if(n+1==5*ck) ck*=10;
    }
  }
  if(seq){ FILE*f=fopen(argv[2],"r"); unsigned long long i,v; u64 cnt=0,mm=0; char line[256];
    while(fgets(line,sizeof line,f)){ if(sscanf(line,"%llu %llu",&i,&v)==2){ cnt++; if(i<=N&&seq[i]!=v) mm++; } }
    printf("b-file check: %llu terms, %llu mismatches\n",(unsigned long long)cnt,(unsigned long long)mm); }
  printf("prime-bound violations at checkpoints: %llu\n",(unsigned long long)bad);
  return 0;
}
