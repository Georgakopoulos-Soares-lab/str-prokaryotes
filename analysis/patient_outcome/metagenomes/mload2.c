/* Reads FASTA (one line per sequence) from standard input and, in one pass,
   1 counts the length of every listed one-base repeat in reads that span it (exact 16 bases before, exact 10 bases after, both strands),
   2 samples canonical 31-mers (1 in SCALE, by hash value) with their counts, to compare isolates,
   3 optionally writes reads that share a 31-mer with a FASTA of baits.
   usage: readloci loci.tsv max_bases out_prefix [baits.fa max_reads]        loci.tsv: name <tab> left 16-mer <tab> unit base <tab> right 10-mer
   compile: gcc -O3 -march=native -o readloci readloci.c */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define SCALE 1500
#define NB 40
typedef uint64_t u64; typedef uint32_t u32;
static int code[256]; static u64 mix(u64 h){h*=0x9E3779B97F4A7C15ULL;h^=h>>32;h*=0xD6E8FEB86659FD93ULL;h^=h>>29;return h;}
typedef struct{char u[10];int ul;char r[11];int id;} L; static L *lo; static int nl; static u32 (*hist)[NB];
static u64 *tk; static int *tv; static u64 tm; /* 16-mer -> list head */ static int *nx;
static u64 bf[1<<17];
static u64 *sk; static u32 *sc; static u64 sm=1<<18,sn=0; static u64 *bk; static u64 bm=1<<16;
static void rc(const char*s,char*o,int n){for(int i=0;i<n;i++){char c=s[n-1-i];o[i]=c=='A'?'T':c=='C'?'G':c=='G'?'C':c=='T'?'A':'N';}o[n]=0;}
static u64 enc(const char*s,int k){u64 v=0;for(int i=0;i<k;i++)v=v<<2|code[(unsigned char)s[i]];return v;}
static void addflank(u64 k,int i){u64 z=mix(k)>>41;bf[z>>6]|=1ULL<<(z&63);u64 h=mix(k)&(tm-1);while(tv[h]>=0&&tk[h]!=k)h=(h+1)&(tm-1);nx[i]=tv[h];tk[h]=k;tv[h]=i;}
/* reverse strand: left flank = reverse complement of the ten bases after the repeat plus nothing else is only ten long, so reads are reverse-complemented instead */
static void scan(const char*s,int n){u64 v=0,M=(1ULL<<32)-1;int g=0;for(int i=0;i<n;i++){int c=code[(unsigned char)s[i]];if(c>3){g=0;continue;}v=(v<<2|c)&M;if(++g<16)continue;
  u64 mm=mix(v),z=mm>>41;if(!(bf[z>>6]>>(z&63)&1))continue;u64 h=mm&(tm-1);while(tv[h]>=0&&tk[h]!=v)h=(h+1)&(tm-1);for(int j=tv[h];j>=0;j=nx[j]){int e=i+1;while(e+lo[j].ul<=n&&!memcmp(s+e,lo[j].u,lo[j].ul))e+=lo[j].ul;if(e+10<=n&&!memcmp(s+e,lo[j].r,10)){int k=(e-i-1)/lo[j].ul;hist[j][k<NB?k:NB-1]++;}}}}
int main(int a,char**v){memset(code,4,sizeof code);for(int i=0;i<256;i++)code[i]=4;code['A']=0;code['C']=1;code['G']=2;code['T']=3;static char b[1<<20],o[1<<20];
 FILE*f=fopen(v[1],"r");int cap=1000000;lo=calloc(cap,sizeof(L));char (*lf)[17]=calloc(cap,17);while(fgets(b,sizeof b,f)){char nm[256],l[64],u[12],r[64];if(sscanf(b,"%255[^\t]\t%63s\t%9s\t%63s",nm,l,u,r)!=4)continue;memcpy(lf[nl],l,16);strcpy(lo[nl].u,u);lo[nl].ul=strlen(u);memcpy(lo[nl].r,r,10);nl++;}fclose(f);
 tm=1<<22;tk=calloc(tm,8);tv=malloc(tm*4);memset(tv,255,tm*4);nx=calloc(nl,4);hist=calloc(nl,sizeof*hist);for(int i=0;i<nl;i++)addflank(enc(lf[i],16),i);
 sk=calloc(sm,8);sc=calloc(sm,4);FILE*rf=0;long mr=0,nr=0;if(a>4){bk=calloc(bm,8);FILE*g=fopen(v[4],"r");while(fgets(b,sizeof b,g)){if(b[0]=='>')continue;int n=strcspn(b,"\r\n");for(int i=0;i+31<=n;i++){char t[32];rc(b+i,t,31);u64 x=enc(b+i,31),y=enc(t,31);if(y<x)x=y;x++;u64 h=mix(x)&(bm-1);while(bk[h]&&bk[h]!=x)h=(h+1)&(bm-1);bk[h]=x;}}fclose(g);sprintf(o,"%s.reads.fa",v[3]);rf=fopen(o,"w");mr=atol(v[5]);}
 double mx=atof(v[2]),nb=0;long reads=0;u64 K=(1ULL<<62)-1,T=~0ULL/SCALE;
 while(fgets(b,sizeof b,stdin)){if(b[0]=='>')continue;int n=strcspn(b,"\r\n");b[n]=0;nb+=n;reads++;if(nl){scan(b,n);rc(b,o,n);scan(o,n);}
  u64 x=0,y=0;int g=0,hit=0;for(int i=0;i<(rf?n:0);i++){int c=code[(unsigned char)b[i]];if(c>3){g=0;continue;}x=(x<<2|c)&K;y=y>>2|(u64)(3-c)<<60;if(++g<31)continue;u64 m=x<y?x:y,q=mix(m+1);if(q<T){u64 h=(q*2654435761ULL>>20)&(sm-1);while(sk[h]&&sk[h]!=q)h=(h+1)&(sm-1);if(!sk[h]){if(sn*2<sm){sk[h]=q;sn++;sc[h]=1;}}else sc[h]++;}
   if(rf&&!hit){u64 h=mix(m+1)&(bm-1);while(bk[h]&&bk[h]!=m+1)h=(h+1)&(bm-1);if(bk[h])hit=1;}}
  if(hit){fprintf(rf,">r%ld\n%s\n",nr++,b);if(nr>=mr)break;} if(nb>=mx)break;}
 if(rf)fclose(rf);sprintf(o,"%s.loci",v[3]);f=fopen(o,"wb");fwrite(hist,sizeof*hist,nl,f);fclose(f);sprintf(o,"%s.kmers",v[3]);f=fopen(o,"wb");for(u64 h=0;h<sm;h++)if(sk[h]&&sc[h]>1){fwrite(&sk[h],8,1,f);u64 c=sc[h];fwrite(&c,8,1,f);}fclose(f);printf("%ld %.0f %ld\n",reads,nb,nr);return 0;}
