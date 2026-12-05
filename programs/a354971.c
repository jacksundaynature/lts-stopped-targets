/* OEIS A354971 (as in the Left to Solve statement oeis-a354971):
 *   a(1) = 1, a(2) = 0; for n >= 3, a(n) = number of k <= n-1 with a(k) = a(n-1-a(n-1)).
 * For n >= 3 one has 1 <= a(n-1) <= n-3 (see the note), so the index n-1-a(n-1) is in [2, n-2] and no truncation occurs;
 * the program checks this.
 * Usage: a354971 N [bfile]
 * Prints: b-file check; at checkpoints max term R, max multiplicity C, least missing positive integer, number of
 * distinct values; max of C - R over all times; histogram of run lengths of equal consecutive terms.
 * Memory: 4 bytes per term plus 8 bytes per possible value (values < 2^24 are assumed and checked). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64; typedef uint32_t u32;
int main(int argc,char**argv){
  u64 N=strtoull(argv[1],0,10); const u64 CAP=1u<<24;
  u32 *a=malloc((N+2)*4); u64 *occ=calloc(CAP,8);
  a[1]=1; a[2]=0; occ[1]=1; occ[0]=1;
  u64 R=1, C=1, maxgap=0, mex=2, distinct=2, run=1, hist[16]={0}, ck=1000, bad=0;
  for(u64 n=3;n<=N;n++){
    u64 last=a[n-1];
    if(!(n==3 || (last>=1 && last+3<=n))) bad++;   /* 1 <= a(n-1) <= n-3 for n >= 4 */
    u64 p=n-1-last; u64 k=occ[a[p]];
    if(k>=CAP){ fprintf(stderr,"cap\n"); return 1; }
    a[n]=(u32)k; if(occ[k]==0) distinct++; occ[k]++;
    if(k>R) R=k; if(occ[k]>C) C=occ[k]; if(C-R>maxgap) maxgap=C-R;
    while(occ[mex]) mex++;
    if(a[n]==a[n-1]) run++; else { hist[run<15?run:15]++; run=1; }
    if(n==ck){ printf("n=%llu max=%llu maxmult=%llu least_missing=%llu distinct=%llu\n",(unsigned long long)n,
       (unsigned long long)R,(unsigned long long)C,(unsigned long long)mex,(unsigned long long)distinct); fflush(stdout); ck*=10; }
  }
  printf("index-range violations: %llu\nmax(C-R) over all times: %llu\nrun lengths:",(unsigned long long)bad,(unsigned long long)maxgap);
  for(int i=1;i<16;i++) if(hist[i]) printf(" %d:%llu",i,(unsigned long long)hist[i]); printf("\n");
  if(argc>2){ FILE*f=fopen(argv[2],"r"); unsigned long long i,v; u64 cnt=0,mm=0; char line[256];
    while(fgets(line,sizeof line,f)) if(sscanf(line,"%llu %llu",&i,&v)==2){ cnt++; if(i<=N&&a[i]!=v) mm++; }
    printf("b-file check: %llu terms, %llu mismatches\n",(unsigned long long)cnt,(unsigned long long)mm); }
  return 0;
}
