#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u;typedef struct{uint32_t c;int i;char un;char r[11];}L;
static int cmp(const void*a,const void*b){uint32_t x=((L*)a)->c,y=((L*)b)->c;return x<y?-1:x>y;}
static int cu(const void*a,const void*b){u x=*(u*)a,y=*(u*)b;return x<y?-1:x>y;}
int main(int c,char**v){static int8_t E[256];memset(E,-1,256);E['A']=0;E['C']=1;E['G']=2;E['T']=3;
 FILE*f=fopen(v[1],"r");char b[4096],l[64],un[8],r[64];long p;int n=0,cap=20000;L*A=malloc(cap*sizeof(L));
 while(fgets(b,4096,f)){if(sscanf(b,"%ld\t%63[A-Z]\t%7[A-Z]\t%63[A-Z]",&p,l,un,r)!=4)return 2;uint32_t h=0;for(int i=0;i<16;i++)h=h*4+E[(int)l[i]];A[n].c=h;A[n].i=n;A[n].un=un[0];strncpy(A[n].r,r,10);A[n].r[10]=0;n++;}
 fclose(f);qsort(A,n,sizeof(L),cmp);unsigned char*B=calloc(1<<21,1);for(int i=0;i<n;i++){uint32_t h=(A[i].c*2654435761u)>>8;B[h>>3]|=1<<(h&7);}
 int*N=malloc(n*4);for(int i=0;i<n;i++)N[i]=-1;
 size_t m=0,M=1<<24;char*s=malloc(M+200);f=fopen(v[2],"r");while(fgets(b,4096,f)){if(m+4200>M){M*=2;s=realloc(s,M+200);}if(b[0]=='>'){memset(s+m,'N',31);m+=31;}else for(char*q=b;*q>' ';q++)s[m++]=*q&~32;}
 memset(s+m,'N',100);m+=60;s[m]=0;size_t K=0,kc=1<<20;u*H=malloc(kc*8);long tot=0;
 {u F=0,R=0,mask=(1ULL<<42)-1;int g=0;for(size_t i=0;i<m;i++){int e=E[(int)s[i]];if(e<0){g=0;continue;}F=(F<<2|e)&mask;R=R>>2|(u)(3-e)<<40;if(++g>=21){tot++;u h=(F<R?F:R)*0x9E3779B97F4A7C15ULL;h^=h>>32;h*=0xD6E8FEB86659FD93ULL;h^=h>>29;if(h<0xFFFFFFFFFFFFFFFFULL/400){if(K==kc){kc*=2;H=realloc(H,kc*8);}H[K++]=h;}}}}
 for(int S=0;S<2;S++){if(S){for(size_t i=0,j=m-1;i<j;i++,j--){char t=s[i];s[i]=s[j];s[j]=t;}for(size_t i=0;i<m;i++)s[i]=s[i]=='A'?'T':s[i]=='T'?'A':s[i]=='C'?'G':s[i]=='G'?'C':'N';memset(s+m,'N',100);}
  uint32_t F=0;int g=0;for(size_t i=0;i<m;i++){int e=E[(int)s[i]];if(e<0){g=0;continue;}F=F<<2|e;if(++g<16)continue;uint32_t h=(F*2654435761u)>>8;if(!(B[h>>3]>>(h&7)&1))continue;int a=0,z=n;while(a<z){int q=(a+z)/2;if(A[q].c<F)a=q+1;else z=q;}
   for(;a<n&&A[a].c==F;a++){int k=0;while(s[i+1+k]==A[a].un)k++;if(!strncmp(s+i+1+k,A[a].r,10)){int*o=N+A[a].i;*o=(*o==-1||*o==k)?k:-2;}}}}
 qsort(H,K,8,cu);size_t w=0;for(size_t i=0;i<K;i++)if(!i||H[i]!=H[i-1])H[w++]=H[i];
 int64_t hd[3]={n,w,tot};fwrite(hd,8,3,stdout);fwrite(N,4,n,stdout);fwrite(H,8,w,stdout);return 0;}
