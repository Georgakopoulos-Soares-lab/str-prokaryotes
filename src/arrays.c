
#include <string.h>
// perfect tandem arrays, primitive unit k=5..9, >=4 full copies. out: start,len,k triplets; returns count
static int prim(const char*u,int k){ for(int d=1;d<k;d++) if(k%d==0){int ok=1; for(int i=d;i<k&&ok;i++) if(u[i]!=u[i-d]) ok=0; if(ok) return 0;} return 1;}
int arrays(const char*s,int n,int*o,int mx){ int c=0; for(int k=5;k<=9;k++){ int r=0; for(int i=k;i<=n;i++){ if(i<n&&s[i]==s[i-k]&&s[i]!='N') r++; else { if(r+k>=4*k){int st=i-r-k; if(prim(s+st,k)&&c<mx){o[3*c]=st;o[3*c+1]=r+k;o[3*c+2]=k;c++;}} r=0; } } } return c; }
