
// score of the best pairing between the 150 bp before and after a gene (same scoring as hairpin.c, score only)
#include <string.h>
#include <stdint.h>
static int8_t P[256][256]; static int rdy=0;
static void init(){ for(int a=0;a<256;a++)for(int b=0;b<256;b++)P[a][b]=-3; P['A']['T']=P['T']['A']=P['G']['C']=P['C']['G']=2; P['G']['T']=P['T']['G']=0; rdy=1; }
void scan(const char*s,const int64_t*st,const int64_t*en,int n,int W,int16_t*out,long L){ if(!rdy)init();
  for(int g=0;g<n;g++){ long a=st[g],b=en[g]; if(a<W||b+W>L){out[g]=-1;continue;} const char*U=s+a-W,*V=s+b; int16_t H[512]; memset(H,0,sizeof(H)); int best=0;
    for(int i=0;i<W;i++){ int16_t d=0; const int8_t*p=P[(unsigned char)U[i]]; int16_t left=0; for(int j=1;j<=W;j++){ int16_t h=d+p[(unsigned char)V[W-j]]; d=H[j]; int16_t u=H[j]-5; if(u>h)h=u; u=left-5; if(u>h)h=u; if(h<0)h=0; H[j]=h; left=h; if(h>best)best=h; } }
    out[g]=best; } }
