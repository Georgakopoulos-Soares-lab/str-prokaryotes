// STR totals per assembly (all contigs pooled): perfect tandem runs, primitive unit 1-9 bp.
// Uses AVX-512 where the processor has it and plain C otherwise; the counts are the same, plain C is slower.
// Same tract definition as strscan.c. Expected counts are computed afterwards from the pooled dinucleotide table.
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef __AVX512BW__
#include <immintrin.h>
static inline uint64_t eqv(const uint8_t*p,const uint8_t*q){ return _mm512_cmpeq_epi8_mask(_mm512_loadu_si512(p),_mm512_loadu_si512(q)); }
static inline uint64_t eqc(const uint8_t*p,int c){ return _mm512_cmpeq_epi8_mask(_mm512_loadu_si512(p),_mm512_set1_epi8((char)c)); }
#else
static inline uint64_t eqv(const uint8_t*p,const uint8_t*q){ uint64_t r=0; for(int i=0;i<64;i++) r|=(uint64_t)(p[i]==q[i])<<i; return r; }
static inline uint64_t eqc(const uint8_t*p,int c){ uint64_t r=0; for(int i=0;i<64;i++) r|=(uint64_t)(p[i]==c)<<i; return r; }
#endif
// letters to 0-3 (255 for anything else)
static void code(uint8_t*o,const char*f,int64_t l,const uint8_t*tb){ int64_t i=0;
#ifdef __AVX512VBMI__
  __m512i LT=_mm512_loadu_si512(tb),m63=_mm512_set1_epi8(63); for(;i+64<=l;i+=64) _mm512_storeu_si512(o+i,_mm512_permutexvar_epi8(_mm512_and_si512(_mm512_loadu_si512(f+i),m63),LT));
#endif
  for(;i<l;i++) o[i]=tb[f[i]&63]; }
#define K 9
#define CM 32
#define HM 32
typedef struct { int64_t len,acgt,gc,nctg,nctg1k; double sl2; int64_t T[4][4]; int64_t n[K+1],bp[K+1],edge[K+1];
  int32_t hist[K+1][CM]; int32_t homo[2][HM]; int64_t name0,nameln; } Agg;
typedef struct { int32_t rec,start,len; int16_t k,copies; uint32_t unit,strand; uint64_t up,dn; int64_t ctg; int64_t clen; } Hit;
static int prim(const uint8_t*u,int k){ for(int j=1;j<k;j++) if(k%j==0){ int ok=1; for(int i=j;i<k;i++) if(u[i]!=u[i-j]){ok=0;break;} if(ok) return 0;} return 1; }
static void scan(const uint8_t*x,int64_t n,Agg*A,uint64_t*m,uint64_t*a,const uint64_t*val,Hit*hits,int64_t*nh,int64_t maxh,int rec,int64_t ctg){
  for(int k=1;k<=K;k++){ if(n<=k) continue; int64_t M=n-k,w=(M+63)>>6;
    for(int64_t i=0;i<w;i++) m[i]=eqv(x+(i<<6),x+(i<<6)+k)&val[i];
    if(M&63) m[w-1]&=(~0ULL)>>(64-(M&63)); m[w]=0; int need=k==1?3:2*k,have=1; memcpy(a,m,(w+1)*8);
    while(have<need){ int s=(need-have)<have?(need-have):have; for(int64_t i=0;i<w;i++) a[i]&=(a[i]>>s)|(a[i+1]<<(64-s)); have+=s; }
    uint64_t prev=0;
    for(int64_t i=0;i<w;i++){ uint64_t s=a[i]&~((a[i]<<1)|prev); prev=a[i]>>63;
      while(s){ int j=__builtin_ctzll(s); s&=s-1; int64_t p=(i<<6)+j,e=p+need; while(e<M&&((m[e>>6]>>(e&63))&1)) e++; int64_t L=e-p+k;
        if(k==1){ int g=(x[p]==1||x[p]==2); A->homo[g][L<HM?L:HM-1]++; if(L<10&&!(g&&L>=9)) continue; if(L>=10){A->n[1]++; A->bp[1]+=L;} }
        else { if(!prim(x+p,k)) continue; int64_t c=L/k; if(c<3) continue; A->hist[k][c<CM?c:CM-1]++; if(L>=10){ A->n[k]++; A->bp[k]+=L; } else continue; }
        if(p==0||p+L==n) A->edge[k]++;
        int keep= k==1? 1 : (k>=5? L>=4*k : L>=6*k); 
        if(keep&&hits&&*nh<maxh&&p>=24&&p+L+24<=n){ int bad=0; uint64_t u1=0,d1=0,u2=0,d2=0; for(int z=0;z<24;z++){ int A_=x[p-24+z],B_=x[p+L+z]; if(A_>3||B_>3){bad=1;break;} u1=u1*4+A_; d1=d1*4+B_; } if(bad) continue;
          for(int z=0;z<24;z++){ u2=u2*4+(3-x[p+L+23-z]); d2=d2*4+(3-x[p-1-z]); } Hit*h=&hits[(*nh)++]; h->rec=rec;h->start=p;h->len=L;h->k=k;h->copies=L/k>32000?32000:L/k; uint32_t u=0; for(int z=0;z<k;z++) u=u*4+x[p+z]; h->unit=u; h->ctg=ctg;h->clen=n;
          if(u1<u2||(u1==u2&&d1<=d2)){h->up=u1;h->dn=d1;h->strand=0;} else {h->up=u2;h->dn=d2;h->strand=1;} } } } } }
// WGS accession: optional NZ_, 4-6 letters, 2 version digits, then >=6 digits. returns length of the prefix (letters+2 digits, NZ_ included) or 0
static int wgs(const char*h,int64_t n){ int i=0; if(n>3&&h[2]=='_') i=3; int s=i; while(i<n&&h[i]>='A'&&h[i]<='Z') i++; int l=i-s; if(l<4||l>6) return 0; int d=i; while(i<n&&h[i]>='0'&&h[i]<='9') i++; return (i-d>=8)?d+2:0; }
// mode 0: every record belongs to one assembly. mode 1: group by WGS prefix and skip all other records. returns groups; *seen counts records
int64_t aggscan(const char*f,int64_t fl,int mode,Agg*R,int64_t maxr,Hit*hits,int64_t maxh,int64_t*nhits,int64_t*seen){
  uint8_t tb[64]; memset(tb,255,64); tb[1]=tb[33]=0; tb[3]=tb[35]=1; tb[7]=tb[39]=2; tb[20]=tb[52]=3;
  int64_t cap=1<<20; uint8_t*x=0; uint64_t*m=0,*a=0,*v=0; int64_t have=0; *nhits=0;*seen=0; int64_t r=-1,i=0; const char*pn=0;int pl=0;
  while(i<fl){ if(f[i]!='>'){ const char*q=memchr(f+i,'\n',fl-i); i=q?q-f+1:fl; continue; }
    const char*q=memchr(f+i,'\n',fl-i); int64_t e=q?q-f:fl; (*seen)++; int64_t b=e+1; const char*nx=b<fl?memchr(f+b,'>',fl-b):0; int64_t z=nx?nx-f:fl; int pf=0;
    if(mode){ pf=wgs(f+i+1,e-i-1); if(!pf){ i=z; continue; } }
    if(r<0||(mode&&(pf!=pl||memcmp(pn,f+i+1,pf)))){ if(r+1>=maxr) break; r++; memset(&R[r],0,sizeof(Agg)); R[r].name0=i+1; R[r].nameln=mode?pf:0; pn=f+i+1; pl=pf; }
    int64_t sz=z-b; if(sz<0) sz=0; if(sz+256>have){ have=(sz+256)*5/4+cap; free(x);free(m);free(a);free(v); x=malloc(have+128); int64_t W=(have>>6)+8; m=malloc(W*8);a=malloc(W*8);v=malloc(W*8); }
    int64_t n=0; while(b<z){ const char*nl=memchr(f+b,'\n',z-b); int64_t g=nl?nl-f:z,l=g-b; code(x+n,f+b,l,tb); n+=l; if(l&&f[g-1]=='\r') n--; b=g+1; }
    i=z; if(n<1) continue; memset(x+n,255,192); Agg*A=&R[r]; int64_t W=(n+63)>>6,ct[4]={0},T[16]={0};
    for(int64_t j=0;j<W;j++){ const uint8_t*y=x+(j<<6); uint64_t p[4],s[4]; for(int u=0;u<4;u++){ p[u]=eqc(y,u); s[u]=eqc(y+1,u); }
      v[j]=p[0]|p[1]|p[2]|p[3]; for(int u=0;u<4;u++){ ct[u]+=__builtin_popcountll(p[u]); for(int w=0;w<4;w++) T[u*4+w]+=__builtin_popcountll(p[u]&s[w]); } }
    v[W]=0; A->len+=n; A->acgt+=ct[0]+ct[1]+ct[2]+ct[3]; A->gc+=ct[1]+ct[2]; A->nctg++; if(n>=1000) A->nctg1k++; A->sl2+=(double)n*n; for(int u=0;u<16;u++) A->T[u>>2][u&3]+=T[u];
    scan(x,n,A,m,a,v,hits,nhits,maxh,(int)r,(int64_t)*seen); }
  free(x);free(m);free(a);free(v); return r+1; }
int64_t aggsize(void){return sizeof(Agg);} int64_t hsize(void){return sizeof(Hit);}
