#include <string.h>
#include <stdlib.h>
// local alignment, match +1 mismatch -2 gap -3; o: i0,i1,j0,j1,matches,len
int sw(const char*a,int n,const char*b,int m,int*o){ int W=m+1; int*H=calloc((size_t)(n+1)*W,sizeof(int)); unsigned char*T=calloc((size_t)(n+1)*W,1); int best=0,bi=0,bj=0;
 for(int i=1;i<=n;i++)for(int j=1;j<=m;j++){ int d=H[(i-1)*W+j-1]+((a[i-1]==b[j-1]&&a[i-1]!='N')?1:-2),u=H[(i-1)*W+j]-3,l=H[i*W+j-1]-3,h=0;unsigned char t=0; if(d>h){h=d;t=1;} if(u>h){h=u;t=2;} if(l>h){h=l;t=3;} H[i*W+j]=h;T[i*W+j]=t; if(h>best){best=h;bi=i;bj=j;} }
 int i=bi,j=bj,M=0,L=0; while(T[i*W+j]){ L++; if(T[i*W+j]==1){M+=a[i-1]==b[j-1];i--;j--;} else if(T[i*W+j]==2)i--; else j--; }
 o[0]=i;o[1]=bi;o[2]=j;o[3]=bj;o[4]=M;o[5]=L; free(H);free(T); return best; }
