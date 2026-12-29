// STR scanner: perfect tandem runs, primitive unit 1-9 bp; per-sequence histograms; first-order Markov simulation
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#define K 9
#define CM 64
#define HM 48
typedef struct { int64_t len, acgt, gc; int64_t n[K+1]; int64_t bp[K+1]; int64_t cov;
  int64_t hist[K+1][CM];   // whole copies >=3 (k>=2), clipped at 63
  int64_t homo[2][HM];     // exact length >=4: [0]=A/T [1]=G/C
  int64_t sn[K+1]; int64_t scov; int64_t shist[K+1][CM]; int64_t shomo[2][HM]; } Rec;
typedef struct { int32_t rec, start, len; int16_t k, copies; uint32_t unit; uint32_t strand; uint64_t up, dn; } Hit; // flanks: 24 bp each, 2 bits per base, canonical strand
static const int MINR[10]={0,8,8,12,12,15,18,21,24,27}; // shortest tract kept as a locus
static uint8_t LUT[256]; static int init=0;
static void ini(void){ if(init) return; memset(LUT,255,256); const char*a="ACGT",*b="acgt"; for(int i=0;i<4;i++){LUT[(int)a[i]]=i;LUT[(int)b[i]]=i;} init=1; }
static int prim(const uint8_t*u,int k){ for(int j=1;j<k;j++) if(k%j==0){ int ok=1; for(int i=j;i<k;i++) if(u[i]!=u[i-j]){ok=0;break;} if(ok) return 0;} return 1; }
// x: codes 0-3, 255 other (each non-ACGT made unique by check <4)
static void scan(const uint8_t*x,int64_t n,int64_t*N,int64_t*BP,int64_t (*H)[CM],int64_t (*HO)[HM],int64_t*cov,uint64_t*m,uint64_t*a,uint64_t*cv,Hit*hits,int64_t*nh,int64_t maxh,int rec){
  int64_t W=(n>>6)+2; memset(cv,0,W*8);
  for(int k=1;k<=K;k++){
    if(n<=k) continue; int64_t M=n-k; int64_t w=(M+63)>>6;
    for(int64_t i=0;i<w;i++){ uint64_t v=0; int64_t b=i<<6; int lim=(M-b)<64?(int)(M-b):64; uint8_t t[64];
      if(lim==64){ for(int j=0;j<64;j++) t[j]=(x[b+j]==x[b+j+k])&(x[b+j]<4); }
      else { memset(t,0,64); for(int j=0;j<lim;j++) t[j]=(x[b+j]==x[b+j+k])&(x[b+j]<4); }
      for(int j=0;j<8;j++){ uint64_t q; memcpy(&q,t+8*j,8); v|=((q*0x0102040810204080ULL)>>56)<<(8*j); } m[i]=v; }
    m[w]=0; int need = k==1?3:2*k; int have=1; memcpy(a,m,(w+1)*8);
    while(have<need){ int s=(need-have)<have?(need-have):have; for(int64_t i=0;i<w;i++) a[i]&=(a[i]>>s)|(a[i+1]<<(64-s)); have+=s; }
    uint64_t prev=0;
    for(int64_t i=0;i<w;i++){ uint64_t s=a[i]&~((a[i]<<1)|prev); prev=a[i]>>63;
      while(s){ int j=__builtin_ctzll(s); s&=s-1; int64_t p=(i<<6)+j; int64_t e=p+need; 
        while(e<M && ((m[e>>6]>>(e&63))&1)) e++;
        int64_t L=e-p+k; 
        if(k==1){ int g=(x[p]==1||x[p]==2); HO[g][L<HM?L:HM-1]++; if(L>=10){ N[1]++; BP[1]+=L; } }
        else { if(!prim(x+p,k)) continue; int64_t c=L/k; if(c>=3){ H[k][c<CM?c:CM-1]++; if(L>=10){ N[k]++; BP[k]+=L; } } else continue; }
        if(L>=10) for(int64_t q=p;q<p+L;q++) cv[q>>6]|=1ULL<<(q&63);
        if(hits && L>=MINR[k] && *nh<maxh && p>=24 && p+L+24<=n){ int bad=0; uint64_t u1=0,d1=0,u2=0,d2=0; for(int z=0;z<24;z++){ int A_=x[p-24+z],B_=x[p+L+z]; if(A_>3||B_>3){bad=1;break;} u1=u1*4+A_; d1=d1*4+B_; } if(bad) continue; for(int z=0;z<24;z++){ u2=u2*4+(3-x[p+L+23-z]); d2=d2*4+(3-x[p-1-z]); } Hit*h=&hits[(*nh)++]; h->rec=rec;h->start=(int32_t)p;h->len=(int32_t)L;h->k=k;h->copies=(int16_t)(L/k>32000?32000:L/k); uint32_t u=0; for(int z=0;z<k;z++) u=u*4+x[p+z]; h->unit=u; if(u1<u2||(u1==u2&&d1<=d2)){h->up=u1;h->dn=d1;h->strand=0;} else {h->up=u2;h->dn=d2;h->strand=1;} }
      } } }
  int64_t c=0; for(int64_t i=0;i<W;i++) c+=__builtin_popcountll(cv[i]); *cov+=c; }
static inline uint64_t rot(uint64_t v,int k){return (v<<k)|(v>>(64-k));}
// fasta text -> records; returns number of records. hdr offsets are written to hoff (start,len pairs). sim: 1 = simulate each record
int64_t strscan(const char*f,int64_t fl,Rec*R,int64_t maxr,int64_t*hoff,Hit*hits,int64_t maxh,int64_t*nhits,uint64_t seed,int sim){
  ini(); uint8_t*x=malloc(fl+128); int64_t W=(fl>>6)+4; uint64_t*m=calloc(W,8),*a=calloc(W,8),*cv=calloc(W,8); uint8_t*tab=malloc(4*65536); *nhits=0; int64_t r=-1,i=0; 
  while(i<fl){ if(f[i]!='>'){ i++; continue; }
    int64_t e=i; while(e<fl&&f[e]!='\n') e++; if(r+1>=maxr) break; r++; hoff[2*r]=i+1; hoff[2*r+1]=e-i-1; Rec*q=&R[r]; memset(q,0,sizeof(Rec)); int64_t n=0; i=e+1;
    while(i<fl&&f[i]!='>'){ const char*nl=memchr(f+i,'\n',fl-i); int64_t z=nl?nl-f:fl; for(int64_t j=i;j<z;j++) x[n+j-i]=LUT[(uint8_t)f[j]]; n+=z-i; if(n&&f[z-1]=='\r') n--; i=z+1; }
    memset(x+n,255,64); int64_t ct[4]={0},T[4][4]={{0}}; for(int64_t j=0;j<n;j++) if(x[j]<4){ ct[x[j]]++; if(x[j+1]<4) T[x[j]][x[j+1]]++; }
    q->len=n; q->acgt=ct[0]+ct[1]+ct[2]+ct[3]; q->gc=ct[1]+ct[2];
    scan(x,n,q->n,q->bp,q->hist,q->homo,&q->cov,m,a,cv,hits,nhits,maxh,(int)r);
    if(sim && q->acgt>=1000){ for(int s=0;s<4;s++){ double S=T[s][0]+T[s][1]+T[s][2]+T[s][3]; if(S<1) S=1; double c=0; int64_t p=0; for(int b=0;b<4;b++){ c+=T[s][b]/S; int64_t y=b==3?65536:(int64_t)(c*65536+.5); while(p<y) tab[s*65536+p++]=b; } }
      uint64_t s0=seed*0x9E3779B97F4A7C15ULL+r+1,s1=seed^0xD1B54A32D192ED03ULL; for(int z=0;z<8;z++){uint64_t t=s0;s1^=t;s0=rot(t,24)^s1^(s1<<16);s1=rot(s1,37);}
      int64_t L=q->acgt; int st=0; int64_t j=0; for(;j+4<=L;j+=4){ uint64_t t=s0,o=t*0x9E3779B97F4A7C15ULL; o^=o>>32; s1^=t; s0=rot(t,24)^s1^(s1<<16); s1=rot(s1,37); 
          st=tab[st*65536+(o&65535)]; x[j]=st; st=tab[st*65536+((o>>16)&65535)]; x[j+1]=st; st=tab[st*65536+((o>>32)&65535)]; x[j+2]=st; st=tab[st*65536+(o>>48)]; x[j+3]=st; }
      memset(x+j,255,64); int64_t bp[K+1]={0}; scan(x,j,q->sn,bp,q->shist,q->shomo,&q->scov,m,a,cv,0,0,0,0); } }
  free(x);free(m);free(a);free(cv);free(tab); return r+1; }
int64_t recsize(void){return sizeof(Rec);} int64_t hitsize(void){return sizeof(Hit);}
