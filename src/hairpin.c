
#include <string.h>
// local alignment of U (5'->3') with reverse of V: base pairing. returns score; out: ui,uj (start,end in U), vi,vj (in V), pairs, len
static int pr(char a,char b){ if((a=='A'&&b=='T')||(a=='T'&&b=='A')||(a=='G'&&b=='C')||(a=='C'&&b=='G'))return 2; if((a=='G'&&b=='T')||(a=='T'&&b=='G'))return 0; return -3;}
int ir(const char*U,int n,const char*V,int m,int*o){ static int H[405][405]; static unsigned char T[405][405]; int best=0,bi=0,bj=0;
 for(int i=0;i<=n;i++)H[i][0]=0; for(int j=0;j<=m;j++)H[0][j]=0;
 for(int i=1;i<=n;i++)for(int j=1;j<=m;j++){int d=H[i-1][j-1]+pr(U[i-1],V[m-j]);int u=H[i-1][j]-5;int l=H[i][j-1]-5;int h=0;unsigned char t=0; if(d>h){h=d;t=1;} if(u>h){h=u;t=2;} if(l>h){h=l;t=3;} H[i][j]=h;T[i][j]=t; if(h>best){best=h;bi=i;bj=j;}}
 int i=bi,j=bj,p=0,L=0; while(i>0&&j>0&&T[i][j]){ L++; if(T[i][j]==1){ if(pr(U[i-1],V[m-j])>0)p++; i--;j--;} else if(T[i][j]==2)i--; else j--; }
 o[0]=i;o[1]=bi;o[2]=m-bj;o[3]=m-j;o[4]=p;o[5]=L; return best;}
