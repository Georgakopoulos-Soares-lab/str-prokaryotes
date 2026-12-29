
// counts, for each repeat locus, the length between two exact 18 bp flanks in every read that spans both
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
static uint64_t *HK; static int32_t *HV,*NX; static uint64_t M; static int NE; static const uint64_t *EK,*EO; 
static inline uint64_t mix(uint64_t x){x^=x>>31;x*=0x9E3779B97F4A7C15ULL;x^=x>>29;return x;}
void init(const uint64_t*a,const uint64_t*b,int n){ // entry e: first flank a[e], second flank b[e]
  if(HV){free(HV);free(NX);} NE=n;EK=a;EO=b;M=1;while(M<(uint64_t)n*8)M<<=1; HV=malloc(M*4);memset(HV,255,M*4);NX=malloc(n*4);
  for(int e=0;e<n;e++){uint64_t h=mix(a[e])&(M-1);NX[e]=HV[h];HV[h]=e;} }
static int8_t T[256]; static int ready=0;
// buffer of whole fastq records; returns number of reads; cnt[e*201+len]
long scan(const char*s,long n,int32_t*cnt,int64_t*bases){
  if(!ready){memset(T,-1,256);T['A']=0;T['C']=1;T['G']=2;T['T']=3;ready=1;}
  const uint64_t K=(1ULL<<36)-1; long i=0,line=0,nr=0; static uint64_t km[1000]; static char ok[1000];
  while(i<n){ const char*e=memchr(s+i,'\n',n-i); long j=e?e-s:n; if(line%4==1){ int L=j-i; if(L>1000)L=1000; nr++; *bases+=L; uint64_t x=0;int r=0;
      for(int p=0;p<L;p++){int b=T[(unsigned char)s[i+p]]; if(b<0){r=0;x=0;b=0;}else r++; x=((x<<2)|b)&K; km[p]=x; ok[p]=r>=18;}
      for(int p=17;p<L;p++) if(ok[p]) for(int32_t q=HV[mix(km[p])&(M-1)];q>=0;q=NX[q]) if(EK[q]==km[p]){ uint64_t w=EO[q]; for(int t=p+18;t<L&&t-p-18<=200;t++) if(ok[t]&&km[t]==w){cnt[(long)q*201+(t-p-18)]++;break;} } }
    line++; i=j+1; }
  return nr; }
