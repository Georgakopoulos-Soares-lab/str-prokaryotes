
// global alignment of E (empty) to L (filled) with free long gap in E: find split. Affine: DP from left (prefix E vs prefix L) and from right; then best insertion.
#include <string.h>
#include <stdlib.h>
static int max3(int a,int b,int c){int m=a>b?a:b;return m>c?m:c;}
// fills S[i] = best over j score and J[i]= argmax j aligning E[0..i) globally with L[0..j) ; both starting anchored loosely at 0
void pre(const char*E,int n,const char*L,int m,int*S,int*J){ int*p=malloc(sizeof(int)*(m+1)),*q=malloc(sizeof(int)*(m+1)); for(int j=0;j<=m;j++)p[j]=-3*j; S[0]=0;J[0]=0;
 for(int i=1;i<=n;i++){ q[0]=-3*i; int b=q[0],bj=0; for(int j=1;j<=m;j++){ int s=(E[i-1]==L[j-1])?1:-2; q[j]=max3(p[j-1]+s,p[j]-3,q[j-1]-3); if(q[j]>b){b=q[j];bj=j;} } S[i]=b;J[i]=bj; int*t=p;p=q;q=t; } free(p);free(q);}
