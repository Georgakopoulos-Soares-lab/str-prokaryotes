
// lengths of reference repeats in an assembly, found by a unique 16-base left flank and a 10-base right flank, and a sketch of 31-mers
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static int8_t C[256]; static int init=0;
static void ini(){ memset(C,-1,256); C['A']=C['a']=0;C['C']=C['c']=1;C['G']=C['g']=2;C['T']=C['t']=3; init=1; }
static inline uint64_t mix(uint64_t x){ x^=x>>33; x*=0xff51afd7ed558ccdULL; x^=x>>33; x*=0xc4ceb9fe1a85ec53ULL; x^=x>>33; return x; }
// seq: codes 0-3, 4 = break. tab: open addressing keys (uint32 code+1 in uint64), val locus
static void scan(const uint8_t*s,int64_t n,const uint64_t*tab,const int32_t*val,uint32_t mask,const uint8_t*unit,const uint8_t*ul,const uint8_t*rf,uint8_t*out){
  uint32_t c=0; int run=0;
  for(int64_t i=0;i<n;i++){ if(s[i]>3){run=0;continue;} c=(c<<2)|s[i]; if(++run<16)continue; uint32_t h=(uint32_t)(mix(c)>>20)&mask;
    while(tab[h]){ if(tab[h]==(uint64_t)c+1){ int l=val[h]; int k=ul[l]; const uint8_t*u=unit+9*l; int64_t j=i+1; int m=0; while(j+k<=n && !memcmp(s+j,u,k) && m<240){j+=k;m+=k;}
        if(j+10<=n){ int mm=0; for(int q=0;q<10;q++) mm+=(s[j+q]!=rf[10*l+q]); if(mm<=1){ if(out[l]==255||out[l]==254) out[l]=m; else if(out[l]!=m) out[l]=253; } else if(out[l]==255) out[l]=254; }
        break; } h=(h+1)&mask; } }
}
int64_t run(const char*fa,int64_t n,const uint64_t*tab,const int32_t*val,uint32_t mask,const uint8_t*unit,const uint8_t*ul,const uint8_t*rf,int nl,uint8_t*out,uint64_t thr,uint32_t*sk,int64_t maxsk,int64_t*bp){
  if(!init)ini(); uint8_t*s=malloc(n+2); int64_t m=0; int hdr=0; int64_t b=0;
  for(int64_t i=0;i<n;i++){ char ch=fa[i]; if(ch=='>'){hdr=1;s[m++]=4;continue;} if(ch=='\n'){hdr=0;continue;} if(hdr||ch=='\r')continue; int8_t c=C[(uint8_t)ch]; s[m++]=c<0?4:c; b++; }
  *bp=b; memset(out,255,nl); scan(s,m,tab,val,mask,unit,ul,rf,out);
  uint64_t f=0,r=0,M=(1ULL<<62)-1; int rn=0; int64_t ns=0;
  for(int64_t i=0;i<m;i++){ if(s[i]>3){rn=0;continue;} f=((f<<2)|s[i])&M; r=(r>>2)|((uint64_t)(3-s[i])<<60); if(++rn<31)continue; uint64_t h=mix(f<r?f:r); if(h<thr&&ns<maxsk) sk[ns++]=(uint32_t)(h&0xffffffffu); }
  for(int64_t i=0,j=m-1;i<=j;i++,j--){ uint8_t a=s[i],d=s[j]; s[i]=d>3?4:3-d; s[j]=a>3?4:3-a; }
  scan(s,m,tab,val,mask,unit,ul,rf,out); free(s); return ns; }
